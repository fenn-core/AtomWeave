import os
import sys
from pathlib import Path

venv = Path(__file__).resolve().parents[1] / '.venv'
if Path(sys.prefix).resolve() != venv.resolve():
    python = venv / 'bin' / 'python'
    os.execv(str(python), [str(python), *sys.argv])

import json
import subprocess
import tomllib

adapters = json.loads(subprocess.check_output([
    sys.executable, '-c',
    'import json; from ovito.vis import StandardRenderer; '
    'print(json.dumps(StandardRenderer.available_adapters()))'
], text=True))
hardware = [a for a in adapters if a['type'] in ('Discrete', 'Integrated', 'External')]
requested = os.environ.get('OVITO_GPU_ADAPTER')
if requested:
    hardware = [a for a in hardware if a['name'] == requested]
if not hardware:
    raise RuntimeError('No matching hardware GPU available for OVITO rendering.')
adapter = next((a for a in hardware if a['type'] == 'Discrete'), hardware[0])
os.environ['OVITO_GPU_ADAPTER'] = adapter['name']
print(f"GPU: {adapter['name']}", flush=True)

import ovito
from ovito.io import import_file
from ovito.modifiers import AssignColorModifier, ComputePropertyModifier, ExpressionSelectionModifier
from ovito.vis import StandardRenderer, Viewport

ovito.enable_logging()

source = Path(sys.argv[1])
first_cluster_count = int(sys.argv[2]) if len(sys.argv) > 2 else None

if source.suffix == '.toml':
    with source.open('rb') as file:
        config = tomllib.load(file)
    output = config['output']
    trajectory = Path(output['directory']) / output['name'] / 'trajectory.xyz'
    clusters = config['initialization']['clusters']
    if len(clusters) > 1:
        p = clusters[0]['particles_per_diameter']
        coords = range(1 - p, p, 2)
        first_cluster_count = sum(
            x*x + y*y + z*z <= p*p
            for x in coords for y in coords for z in coords
        )
else:
    trajectory = source

trajectory = trajectory.resolve(strict=True)
blue = (117 / 255, 188 / 255, 232 / 255)
amber = (239 / 255, 177 / 255, 109 / 255)
background = (16 / 255, 21 / 255, 28 / 255)
size = (3840, 2160)

pipeline = import_file(str(trajectory))
pipeline.modifiers.append(ComputePropertyModifier(output_property='Radius', expressions=('0.5',)))
pipeline.modifiers.append(AssignColorModifier(color=blue))

if first_cluster_count is not None:
    pipeline.modifiers.append(ExpressionSelectionModifier(expression=f'ParticleIndex >= {first_cluster_count}'))
    pipeline.modifiers.append(AssignColorModifier(color=amber, keep_selection=False))

pipeline.add_to_scene()
cell_vis = pipeline.compute().cell.vis
cell_vis.enabled = True

viewport = Viewport(type=Viewport.Type.Ortho, camera_dir=(0, 0, -1))
perspective = Viewport(type=Viewport.Type.Perspective, camera_dir=(0.35, 0.65, -1.0))
viewport.zoom_all(size=size)
perspective.zoom_all(size=size)
cell_vis.enabled = False

renderer = StandardRenderer(ambient_occlusion=True, shadows=True)

session = trajectory.parent / 'visualization.ovito'
ovito.scene.save(str(session))
print(f'Saved scene: {session}', flush=True)

video = trajectory.parent / 'animation.mp4'
print(f'Rendering {pipeline.source.num_frames} frames: {video}', flush=True)
viewport.render_anim(filename=str(video), size=size, fps=30,
                     background=background, renderer=renderer)
print(f'Finished: {video}', flush=True)

video = trajectory.parent / 'animation_perspective.mp4'
print(f'Rendering {pipeline.source.num_frames} frames: {video}', flush=True)
perspective.render_anim(filename=str(video), size=size, fps=30,
                        background=background, renderer=renderer)
print(f'Finished: {video}', flush=True)
