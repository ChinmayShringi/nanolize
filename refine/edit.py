"""One 24 fps positive EDL for both tracks, the GPU queue and all deliverables.

Frames use one-based inclusive endpoints, matching reference/edit.json.
A cut is a different camera OR an ellipse within one camera. A sample
at a cut belongs to the incoming shot. There are 2,000 samples per frame.
"""
from dataclasses import dataclass,asdict
from pathlib import Path
import csv,json

ROOT=Path(__file__).resolve().parents[1]
EDIT=json.loads((ROOT/'reference/edit.json').read_text())
FPS=24
# An extra exposure between the two high-speed camera rolls. Existing
# plates end at 88. The packed simulation contains handles through 96.
EXTENSIONS={'LB.S2':{90}}
MODIFIED={
    'LA.S1','LB.S1','LB.S2','LB.S3','LB.S4','LB.S5','LB.S6','LC.S1','LC.S2','LC.S3','LC.Lift','LC.S5',
    'LD.S1','LD.S2','LD.S3','LD.S4','LD.S5','LE.S1','LE.S2','LE.S3','LE.S4',
    'D.Cover','D.Port','D.Stage','D.Aft',
    'D.Parking','D.Ignition','D.Dawn','D.S1','D.S2','D.Arm','D.Turn','D.S3','D.S4','D.S5','D.Extract','D.S6',
    'E.Brake','F.S1','F.Clear','F.S2','F.Window','F.S3','F.S4',
    'F.Inverted','F.Goodbye','F.Depart','G.S1','G.S2','G.S3','G.S4','G.S5','H.Card',
    'I.S1','I.S2','I.S3','I.S5','I.West','I.Track','I.Cross','I.S6','I.DAC',
    'J.S2','J.S3','J.S4','J.Probe','J.Bell','J.S6',
}


def clock(f):
    second,fr=divmod(f-1,FPS)
    hh,ss=divmod(second,3600)
    mm,ss=divmod(ss,60)
    return f'{hh:02d}:{mm:02d}:{ss:02d}:{fr:02d}'


@dataclass(frozen=True)
class Cut:
    index:int
    key:str
    f:int
    g:int
    a:int
    b:int
    changed:bool
    take:tuple=()

    @property
    def n(self):return self.g+1-self.f

    def frames(self):
        for i in range(self.n):
            yield self.f+i,self.key,self.take[i] if self.take else min(self.a+i,self.b)


class Film(list):
    @property
    def n(self):return self[-1].g if self else 0

    def add(self,key,a,b,length=None):
        if length:assert a==b
        n=length or (b-a+1)
        assert n>0
        self.append(Cut(len(self)+1,key,self.n+1,self.n+n,a,b,key in MODIFIED))

    def frames(self):
        for c in self:yield from c.frames()

    def sample(self,key,indices):
        a=tuple(indices)
        assert len(a)==len(set(a))>0 and a==tuple(sorted(a))
        if a[-1]-a[0]+1==len(a):self.add(key,a[0],a[-1])
        else:self.append(Cut(len(self)+1,key,self.n+1,self.n+len(a),a[0],a[-1],key in MODIFIED,a))

    def first(self,key,src=None):
        for c in self:
            if c.key==key and (src is None or c.a<=src<=c.b):
                if c.take and src is not None:
                    if src not in c.take:continue
                    return c.f+c.take.index(src)
                return c.f+(0 if src is None else src-c.a)
        raise KeyError((key,src))

    def save(self,path):
        path.parent.mkdir(parents=True,exist_ok=True)
        with path.open('w',newline='') as fp:
            w=csv.DictWriter(fp,[*asdict(self[0]),'n','in_tc','last_tc'])
            w.writeheader()
            for c in self:
                w.writerow(dict(**asdict(c),n=c.n,in_tc=clock(c.f),last_tc=clock(c.g)))


def baseline():
    a=Film()
    for row in EDIT['clips']:
        a.add(row['clip'],row['from'],row['to'])
    a.add('T.S1',140,140,EDIT['hold'])
    assert a.n==EDIT['frames']==5578
    return a


def landing(intercut):
    x=Film()
    if intercut:
        for k,a,b in [('I.S6',1,167),('I.Track',168,357),('I.S6',358,549),
                      ('I.Cross',550,732),('I.S6',733,1225)]:
            x.add(k,a,b)
    else:x.add('I.S6',1,1225)
    # J1, J212, J282, J335 and J432. J353 is both the commanded
    # engine cutoff and the start of the remaining ballistic flight.
    for k,a,b in [('J.S2',1,70),('J.S3',4,56),('J.S4',1,97),('J.S5',1,70),
                  ('J.Probe',1,160),('J.Bell',1,173),('J.S6',1,312)]:
        x.add(k,a,b)
    assert x.n==90*FPS and x.first('J.S4',19)-x.first('J.S3',39)==36
    assert x.first('J.S3',39)==1014+317
    return x


LAUNCH_CLOCKS={
    'LA.S1':(-82.,24.),'LA.S2':(-8.9-103/24.,24.),
    'LB.S1':(-8.90,144.),'LB.S2':(-6.45,35.),'LB.S3':(-3.8625,64.),
    'LB.S4':(-2.22,40.),'LB.S5':(-.46,180.),'LB.S6':(-.06,50.),
    'LC.S1':(1.70,48.),'LC.S2':(3.,30.),'LC.S3':(5.0625,35.),
    'LC.Lift':(.30,24.),'LC.S5':(10.80-35*2.8/69,69/2.8),
    'LD.S1':(20.,24.),'LD.S2':(31.1-35/24.,24.),'LD.S3':(66.3-35/24.,24.),
    'LD.S4':(90.-35/24.,24.),'LD.S5':(110.-69/24.,24.),
}


def assert_monotonic_launch(film):
    """Guarantee every Act L launch cut moves strictly forward in mission T."""
    prev=None
    for c in film:
        if c.key not in LAUNCH_CLOCKS:continue
        t0,rate=LAUNCH_CLOCKS[c.key]
        t_in=t0+(c.a-1)/rate
        t_out=t0+(c.b-1)/rate
        assert t_out>=t_in,(c.key,t_in,t_out)
        if prev is not None:
            assert t_in>prev[1],(prev,c.key,t_in)
        prev=(c.key,t_out)


def theatrical():
    base=baseline()
    x=Film()
    def orig(a,b):
        for cut in base[a-1:b]:x.add(cut.key,cut.a,cut.b)
    orig(1,3)
    # At 35 and 64 fps the original intercut moved the ignition clock
    # backwards twice. Play each continuous negative once.
    x.add('LB.S2',1,88)
    x.add('LB.S3',1,105)
    orig(8,13)
    # Strictly monotonic launch: LC.S3 ends at T+6.805 s (z=44.89 m); pick up
    # LC.Lift at frame 158 (T+6.842 s, z=45.41 m) so mission time and altitude
    # never rewind across the wide lagoon climb into LC.S5 (T+9.380 s, z=90.48 m).
    x.add('LC.Lift',158,218)
    orig(15,24)
    x.add('D.Cover',1,118)
    x.add('D.Port',1,103)
    x.add('D.Stage',1,91)
    x.add('D.Aft',92,234)
    x.add('D.Parking',1,144)
    x.add('D.Ignition',1,156)
    x.add('D.Dawn',1,214)
    orig(25,26)
    x.add('D.Arm',106,204)
    x.add('D.Turn',1,238)
    x.add('D.S3',1,124)
    orig(28,28)
    x.add('D.S5',1,185)
    x.add('D.Extract',1,182)
    orig(30,34)
    x.add('E.Brake',1,64)
    x.add('F.S1',1,119)
    x.add('F.Clear',1,70)
    orig(36,36)
    x.add('F.Window',1,144)
    orig(37,38)
    x.add('F.Inverted',1,204)
    x.add('F.Goodbye',1,144)
    x.add('F.Depart',1,268)
    orig(39,40)
    x.add('G.S3',1,36)
    x.add('G.S3',37,94)
    orig(42,43)
    # H/shot_s2.py runs shot_s2_displays.retime after building the set.
    # Its clocks begin at :26.71, followed by :30.00 in S1. The insert
    # covers the later check and the cut to the AIR GND switch at :52.
    x.add('H.S2',1,70)
    x.add('H.S1',1,61)
    x.add('H.Card',1,116)
    orig(46,46)
    x.add('I.S1',1,140)
    x.add('I.S2',1,323)
    x.add('I.S3',1,229)
    orig(50,50)
    x.add('I.S5',1,62)
    x.add('I.West',1,156)
    x.add('I.S5',63,136)
    x.add('I.DAC',1,240)
    x.add('I.S5',137,176)
    for c in landing(True):x.add(c.key,c.a,c.b)
    orig(59,59)
    x.add('T.S1',140,140,EDIT['hold'])
    assert x.first('T.S1')-x.first('I.S6')==2160
    assert_monotonic_launch(x)
    return x


def real_launch():
    # Monotonic time, 24 distinct exposures per second. Select the nearest
    # available image on the high-speed cameras. No synthesized in-betweens.
    clocks=[
        ('LB.S2',-6.45,35.,90),('LB.S3',-3.8625,64.,105),('LB.S4',-2.22,40.,70),
        ('LB.S5',-.46,180.,70),('LB.S6',-.06,50.,88),('LC.Lift',.30,24.,218),
        ('LC.S5',10.80-35*2.8/69,69/2.8,105)]
    x=Film()
    times=[]
    for i,(key,t0,speed,n) in enumerate(clocks):
        past=round((clocks[i+1][1]+6.45)*FPS) if i+1<len(clocks) else 482
        indices=[max(1,min(n,1+round((j/FPS-6.45-t0)*speed))) for j in range(x.n,past)]
        times.extend(t0+(a-1)/speed for a in indices)
        x.sample(key,indices)
    assert x.first('LC.Lift')==163 and x.first('LC.S5')==381
    assert all(b>a for a,b in zip(times,times[1:]))
    assert max(abs(j/FPS-6.45-t) for j,t in enumerate(times))<=1/48
    return x


def cuts():
    return {'apollo11':theatrical(),'landing90':landing(False),'liftoff':real_launch()}


def required():
    todo={}
    for x in cuts().values():
        for c in x:
            if c.changed:todo.setdefault(c.key,set()).update(c.take or range(c.a,c.b+1))
    assert set(todo)==MODIFIED
    for key,seq in EXTENSIONS.items():todo.setdefault(key,set()).update(seq)
    return {k:sorted(ff) for k,ff in todo.items()}


if __name__=='__main__':
    for name,film in {'original':baseline(),**cuts()}.items():
        film.save(ROOT/'out/refine/edit'/(name+'.csv'))
        print(name, len(film),film.n,clock(film.n+1))
    print('Frames for Cycles',sum(map(len,required().values())))
