"""Build just the reference terrain, to check the first sensor crossing."""
from pathlib import Path
import os
os.environ.setdefault('C2V_ASSETS',str(Path(__file__).resolve().parents[1]/'assets'))
import sys
import bpy
import numpy as np
work=Path(sys.argv[sys.argv.index('--')+1]).resolve()
sys.path.insert(0,str(work/'src/kit'))
import shared
import landing

original=landing.surface
def store(xs,ys,z):
    original(xs,ys,z)
    np.savez_compressed(work/'surface.npz',x=xs,y=ys,z=z)
landing.surface=store
bpy.ops.wm.read_factory_settings(use_empty=True)
shared.tranquility('Test',stones=False,contact_frame=317)
print('INITIAL SWITCH',landing.SENSORS,landing.PROBES[11])
