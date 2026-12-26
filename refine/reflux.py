"""Build the unsteady near-field aerosol of LC.S1 in pad coordinates."""
from pathlib import Path
import argparse, subprocess, os, json
import rise


def run():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--grid',type=int,default=168)
    p.add_argument('--iterations',type=int,default=32)
    p.add_argument('--rate',type=float,default=875.)
    p.add_argument('--threads',type=int,default=10)
    h=p.parse_args()
    out=h.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    src=Path(__file__).with_name('return_flow.cpp')
    program=out/'flow'
    subprocess.run(['g++','-Wall','-Wextra','-O3','-std=c++17','-fopenmp','-fno-math-errno',
                    str(src),'-o',str(program)],check=True)
    track=[]
    for tick in range(-132,126):
        t=1.7+tick/96.
        y=rise.height(t)
        v=(rise.height(t+.0005)-rise.height(t-.0005))*1000.
        track.append('%d %.7f %.7f %.7f\n'%(tick,t,y,v))
    (out/'input.txt').write_text(''.join(track))
    args=vars(h).copy()
    del args['output']
    (out/'case.json').write_text(json.dumps(args,indent=2)+'\n')
    with (out/'input.txt').open() as src:
        subprocess.run([str(program),str(out),str(h.grid),str(h.iterations),str(h.rate)],
             stdin=src,env=dict(os.environ,OMP_NUM_THREADS=str(h.threads),OMP_WAIT_POLICY='PASSIVE'),check=True)


if __name__=='__main__':run()
