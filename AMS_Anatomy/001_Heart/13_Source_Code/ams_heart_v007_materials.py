"""v007: make every procedural surface pattern stick to the tissue while it beats, and add muscle surface detail.
* Each mesh gets a point attribute 'rest_co' (its rest / end-diastole object coordinates). Shape keys do not change
  it, so every shader that read Texture Coordinate > Object (which follows the deforming mesh and made the fine
  noise slide over the beating surface) now reads 'rest_co' instead: the pattern moves with the muscle.
* Muscle detail: endocardium, trabeculae / papillary muscles and ventricular epicardium get a second, fibre-scale
  relief (noise stretched along one axis, ~0.25 x 1.5 mm), stronger bump and a slightly less glossy coat.
Run: python ams_heart_v007_materials.py <in.blend> <out.blend>
"""
import sys
import numpy as np
import bpy
src, out = sys.argv[-2:]
bpy.ops.wm.open_mainfile(filepath=src)
for o in bpy.data.objects:
    if o.type != 'MESH':
        continue
    me = o.data
    n = len(me.vertices); co = np.empty(n * 3, np.float32); me.vertices.foreach_get('co', co)
    if 'rest_co' in me.attributes:
        me.attributes.remove(me.attributes['rest_co'])
    a = me.attributes.new('rest_co', 'FLOAT_VECTOR', 'POINT'); a.data.foreach_set('vector', co)
relinked = 0
for m in bpy.data.materials:
    if not m.use_nodes:
        continue
    nt = m.node_tree
    for tc in [nd for nd in nt.nodes if nd.type == 'TEX_COORD']:
        links = [l for l in nt.links if l.from_node == tc and l.from_socket.name == 'Object']
        if not links:
            continue
        at = nt.nodes.new('ShaderNodeAttribute'); at.attribute_type = 'GEOMETRY'; at.attribute_name = 'rest_co'
        at.location = tc.location
        for l in links:
            to = l.to_socket; nt.links.remove(l); nt.links.new(at.outputs['Vector'], to); relinked += 1
MUSCLE = {'AMS_MAT_Endocardium': (0.13, 0.45), 'AMS_MAT_Myocardium_Trabecular': (0.2, 0.32),
          'AMS_MAT_Epicardium_Ventricular': (0.12, 0.45)}
for mn, (fib_strength, coat) in MUSCLE.items():
    m = bpy.data.materials[mn]; nt = m.node_tree
    b = [nd for nd in nt.nodes if nd.type == 'BSDF_PRINCIPLED'][0]
    bump = [nd for nd in nt.nodes if nd.type == 'BUMP'][0]
    b.inputs['Coat Weight'].default_value = coat
    at = nt.nodes.new('ShaderNodeAttribute'); at.attribute_type = 'GEOMETRY'; at.attribute_name = 'rest_co'
    mp = nt.nodes.new('ShaderNodeMapping'); mp.inputs['Scale'].default_value = (1.0, 1.0, 0.18)
    mp.inputs['Rotation'].default_value = (0.55, 0.0, 0.9)     # fibre-like streaks oblique to the long axis
    nz = nt.nodes.new('ShaderNodeTexNoise'); nz.inputs['Scale'].default_value = 1.0 / 0.00045
    nz.inputs['Detail'].default_value = 4.0; nz.inputs['Distortion'].default_value = 0.35
    b2 = nt.nodes.new('ShaderNodeBump'); b2.inputs['Strength'].default_value = fib_strength
    b2.inputs['Distance'].default_value = 0.0002
    nt.links.new(at.outputs['Vector'], mp.inputs['Vector']); nt.links.new(mp.outputs['Vector'], nz.inputs['Vector'])
    nt.links.new(nz.outputs['Fac'], b2.inputs['Height'])
    # chain: fibre bump feeds the existing bump's normal input
    nt.links.new(b2.outputs['Normal'], bump.inputs['Normal'])
    bump.inputs['Strength'].default_value = bump.inputs['Strength'].default_value * 1.6
print('relinked', relinked)
bpy.ops.wm.save_as_mainfile(filepath=out, compress=False)
print('saved', out)
