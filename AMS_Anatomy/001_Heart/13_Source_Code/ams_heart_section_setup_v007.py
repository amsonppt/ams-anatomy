"""AMS Heart v007 (Gate 4 rework): finish the beating four-chamber section scene.

1. The cut-surface texture becomes a cyclic 48-frame image sequence (SEC_Four_Chamber_v007_0001..0048.png from
   ams_heart_section_warp_v007.py), so the muscle pattern moves with the wall instead of staying still.
2. A small Geometry Nodes step after the Boolean cut on the fat, coronary artery and cardiac vein objects deletes
   loose pieces whose total surface is under ISLAND_MM2. Those are slivers the plane shaves off as the heart moves
   through it; they appeared and vanished frame to frame as flickering specks at the cut edge.
3. The same step on the heart tissue with a large threshold (TISSUE_MM2) keeps only the heart itself: vessel pieces
   that lie behind the plane but whose link to the heart lies in front of it (the descending end of the aortic arch,
   the right pulmonary artery stub) were left floating on their own in the cut view.
usage: python ams_heart_section_setup_v007.py <section.blend in> <first sequence png> <section.blend out> [island_mm2=2.5] [tissue_mm2=10000]
"""
import sys, bpy
a = sys.argv[sys.argv.index('--') + 1:] if '--' in sys.argv else sys.argv[1:]
src, seq0, dst = a[:3]
ISLAND_MM2 = float(a[3]) if len(a) > 3 else 2.5
TISSUE_MM2 = float(a[4]) if len(a) > 4 else 10000.0
bpy.ops.wm.open_mainfile(filepath=src)

im = bpy.data.images['SEC_Four_Chamber.png']
im.filepath = seq0
im.source = 'SEQUENCE'
im.name = 'SEC_Four_Chamber_v007_Beat'
for m in bpy.data.materials:
    if not m.node_tree:
        continue
    for n in m.node_tree.nodes:
        if n.type == 'TEX_IMAGE' and n.image == im:
            iu = n.image_user
            iu.frame_duration = 48; iu.frame_start = 1; iu.frame_offset = 0
            iu.use_cyclic = True; iu.use_auto_refresh = True
            print('sequence on', m.name, n.name)

# island filter node group
ng = bpy.data.node_groups.new('AMS_GN_Remove_Small_Islands', 'GeometryNodeTree')
ng.interface.new_socket('Geometry', in_out='INPUT', socket_type='NodeSocketGeometry')
ng.interface.new_socket('Geometry', in_out='OUTPUT', socket_type='NodeSocketGeometry')
s_thr = ng.interface.new_socket('Min Island Area', in_out='INPUT', socket_type='NodeSocketFloat')
N = ng.nodes; L = ng.links
gi = N.new('NodeGroupInput'); go = N.new('NodeGroupOutput')
isl = N.new('GeometryNodeInputMeshIsland')
area = N.new('GeometryNodeInputMeshFaceArea')
acc = N.new('GeometryNodeAccumulateField'); acc.data_type = 'FLOAT'; acc.domain = 'FACE'
cmp = N.new('FunctionNodeCompare'); cmp.data_type = 'FLOAT'; cmp.operation = 'LESS_THAN'
dele = N.new('GeometryNodeDeleteGeometry'); dele.domain = 'FACE'
L.new(area.outputs['Area'], acc.inputs['Value'])
L.new(isl.outputs['Island Index'], acc.inputs['Group ID'])
L.new(acc.outputs['Total'], cmp.inputs['A'])
L.new(gi.outputs['Min Island Area'], cmp.inputs['B'])
L.new(gi.outputs['Geometry'], dele.inputs['Geometry'])
L.new(cmp.outputs['Result'], dele.inputs['Selection'])
L.new(dele.outputs['Geometry'], go.inputs['Geometry'])

objs = [bpy.data.objects[n] for n in ('AMS_HRT_Epicardial_Fat_LOD0', 'AMS_HRT_Coronary_Arteries_LOD0', 'AMS_HRT_Cardiac_Veins_LOD0')]
scales = {round(o.matrix_world.to_scale()[0], 6) for o in objs}
assert len(scales) == 1, scales                             # one threshold serves all three
unit_mm = 1000.0 * scales.pop()                             # object units -> mm (meshes are stored in metres)
s_thr.default_value = ISLAND_MM2 / unit_mm ** 2
for o in objs:
    md = o.modifiers.new('AMS_Section_Small_Islands', 'NODES'); md.node_group = ng
    print('island filter on', o.name, 'threshold', s_thr.default_value, [m.name for m in o.modifiers])
ng2 = ng.copy(); ng2.name = 'AMS_GN_Keep_Heart_Only'
thr2 = [it for it in ng2.interface.items_tree if getattr(it, 'name', '') == 'Min Island Area'][0]
o = bpy.data.objects['AMS_HRT_Heart_Tissue_LOD0']
thr2.default_value = TISSUE_MM2 / (1000.0 * o.matrix_world.to_scale()[0]) ** 2
md = o.modifiers.new('AMS_Section_Keep_Heart_Only', 'NODES'); md.node_group = ng2
print('island filter on', o.name, 'threshold', thr2.default_value, [m.name for m in o.modifiers])

bpy.ops.wm.save_as_mainfile(filepath=dst, compress=False)
print('saved', dst)
