"""Audio EDL. Recordings are trimmed only at the boundaries of the takes.

Two independent clocks: an event on the film and a sample in the recording.
Voice times use the decoded MP3 files, in seconds. They must not be taken
as telemetry. Radio lag, the PAO feed and speech itself introduce delays.
"""
from dataclasses import dataclass,asdict
import argparse
import csv
import hashlib
from pathlib import Path
from urllib.request import Request, urlopen
from edit import FPS,clock

RATE=48000
SPF=RATE//FPS
NASA='https://www.nasa.gov/wp-content/uploads/2015/03/Apollo-11_Day-0'
JSC='https://apollojournals.org/alsj/a11/a11a102'
SOURCES={
    'separation':('https://apollojournals.org/afj/ap11fj/audio/a11_1002902.mp3',
                  'daef4b141e00f5ba7d0806de6645b7c5cbe06e4987bbe8387c78e3c69c8e0c22'),
    'ag0000000ag':('https://apollojournals.org/afj/ap11fj/audio/a11_0000000ag.mp3',
                   'c47fd8cf63b3f92c3ef0c5c2db95f41085fd5b221336083179753e674061e11b'),
    'day1':(NASA+'1-Highlights.mp3','f6ec3f8b7cb9d7615036c0663b1bac2b4eec9f9762e94b5f109dd3d3edc376d8'),
    'day4':(NASA+'4-Highlights.mp3','44e8c981b94f8515f7f8298cd4e09f450edc41cff848d04c0d22fc616464e768'),
    'day5':(NASA+'5-Highlights.mp3','28673f7f3ecaece96221fb04e2291f9b94692bc580f4026adaca990bbcf9119d'),
    'prePDI':(JSC+'1133-3114.mp3','cb2accc8fb90303435f0681510b2c1e49b4aab65187954e0b2858997433a13bd'),
    'paoloop':(JSC+'3114-4746.mp3','f08a8f45ffe6effcde4954924de5414a63111e1fa33322646dccfbcc8f17ac83'),
}
BED='78428cc4d2e2af88a5daf94509c04577a61eccb221023bc11d878e0405f45cc7'


@dataclass
class Take:
    source:str
    a:float
    b:float
    start:int
    note:str
    level:float=-21.5
    fade:float=.095

    @property
    def end(self):return self.start+round(self.b*RATE)-round(self.a*RATE)

    def at(self,s):return self.start+round(s*RATE)-round(self.a*RATE)


def takes(name,film):
    def at(key,src=None):return (film.first(key,src)-1)*SPF
    def anchor(source,left,right,s,where,note,level=-21.5,fade=.095):
        return Take(source,left,right,where-round(s*RATE)+round(left*RATE),note,level,fade)
    items=[]
    if name=='apollo11':
        # The last seconds of the countdown are heard without a cut on
        # the separate real-time edit. The main edit leaves space for the
        # actual visual ignition sequence and the five slow-motion shots.
        items.append(anchor('day1',111.479,119.41,119.41,at('LB.S2'),'Guidance and start sequence',-21.5,.025))
        # Split the post-zero PAO feed only at its two natural speech pauses
        # (0.56 s after "All engines running" and 1.60 s before "Tower cleared")
        # so the strictly monotonic slow-motion ascent hits every call on cue:
        # "Zero" on holddown release (LB.S6 f19 = T+0.30 s), "Liftoff" across
        # pad/tower climb (LC.S2..LC.Lift), and "Tower cleared" on crane crossing
        # (LC.S5 f36 = T+10.80 s).
        items.extend([
            anchor('day1',125.28,128.18,126.02,at('LB.S6',19),'Zero and release',-19.9,.10),
            anchor('day1',128.18,135.30,128.46,at('LC.S2',12),'Liftoff',-19.9,.10),
            anchor('day1',136.10,140.84,136.52,at('LC.S5',36),'Tower clearance',-19.9,.053),
        ])
    if name=='liftoff':
        # In the released PAO tape the word "zero" is at about 125.6 s.
        # T+0.30 s is frame 1 of the continuous 24 fps lagoon photograph.
        items.append(anchor('day1',119.27,139.32,126.02,at('LC.Lift'),'Tower clearance',-19.9,.053))
    if name=='apollo11':
        # AFJ mission audio, full PCM decode. These are spotted against
        # the recovered words. Seeking into this VBR recording by byte
        # offset puts the call on the third stage nearly two seconds late.
        ag='ag0000000ag'
        items.extend([
            anchor(ag,146.82,148.56,147.22,at('LE.S1',81),'Inboard cutoff',-20.9,.084),
            anchor(ag,174.50,178.40,174.94,at('LE.S2',58),'First staging and ignition',-20.6,.125),
            anchor(ag,202.99,211.31,209.19,at('D.Cover',62),'Interstage then tower jettison',-20.8,.09),
            anchor(ag,226.27,229.14,226.62,at('D.Port',30),'Collins finally has a window',-20.8,.115),
            anchor(ag,563.31,565.33,563.73,at('D.Aft',186),'Second staging and ignition',-21.0,.087),
            anchor('day1',187.30,192.79,187.73,at('D.Parking',19),'Parking orbit confirmation',-21.6,.10),
            anchor('day1',220.86,223.92,222.01,at('D.Ignition',113),'S-IVB restart call',-21.2,.14),
            anchor('day1',260.39,263.71,262.08,at('D.S1',36),'S-IVB restart cutoff',-22.8,.23),
            anchor('day1',578.62,581.86,579.22,at('D.S2',49),'Awaiting confirmation',-22.0,.14),
            anchor('day1',614.80,618.70,615.44,at('D.S3',26),'Radio check',-22.1,.13),
            anchor('day1',669.13,674.91,669.13,at('D.S5',42),'Docking confirmation',-21.2,.06),
            anchor('day1',2192.65,2197.36,2192.65,at('D.Extract',2),'LM ejection clearance',-21.8,.065),
            anchor('day1',2221.24,2227.91,2221.91,at('D.Extract',142),'Separation and cryo pressure',-21.7,.08),
            # The GO precedes loss of signal. No downlink is heard while
            # the service propulsion system actually fires on the far side.
            anchor('day4',10.84,14.67,14.67,at('E.S4')-round(.88*RATE),'LOI clearance',-21.6),
            anchor('day4',17.07,19.83,19.83,at('E.S4',50),'LOI readback'),
            anchor('day5',2.50,10.63,5.82,at('F.Window',73),'Eagle after undocking'),
            anchor('separation',509.69,517.25,510.14,at('F.Inverted',31),'Inspection from Columbia',-21.7,.16),
            anchor('separation',591.39,596.43,591.80,at('F.Goodbye',31),'Crew farewell',-21.4,.17),
            anchor('separation',651.48,653.22,651.96,at('F.Depart',99),'Columbia confirms thrust',-21.2,.18),
            anchor('prePDI',1004.01,1008.67,1006.69,at('G.S1'),'Columbia relays powered descent clearance',-21.3,.26),
            anchor('paoloop',422.16,439.42,424.62,at('G.S3',38),'Earth, Delta-H and first 1202'),
            anchor('paoloop',452.40,461.12,457.99,at('H.S3',18),'Air to ground decision'),
            anchor('paoloop',478.414,484.03,478.51,at('I.S1',15),'Second 1202',-21.7,.014),
            # The speaker pauses three times. Omit two spaces between
            # complete phrases so the GO finishes on the 1201 display.
            anchor('paoloop',661.98,664.07,662.59,at('I.S2',39),'Third alarm',-21.5,.043),
            anchor('paoloop',665.84,669.98,665.95,at('I.S2',78),'1201 and readback',-21.5,.055),
            anchor('paoloop',671.33,674.14,671.43,at('I.S2',181),'1201 clearance',-21.5,.044),
            anchor('paoloop',701.21,714.22,704.54,at('I.S3',74),'Last 1202, LPD 35 and 33 degrees'),
            anchor('paoloop',729.94,732.59,730.26,at('I.S5',1),'400 feet'),
            anchor('paoloop',735.47,738.57,735.78,at('I.West',61),'350 feet'),
            anchor('paoloop',779.17,793.92,780.62,at('I.S5',92),'220 feet, forward speed and descent'),
        ])
    if name in ('apollo11','landing90'):
        # Preserve all pauses, overlaps and Quindar tones. No invented
        # cabin-only "Shutdown" or reconstructed missing syllables.
        items.append(Take('paoloop',807.73,897.73,at('I.S6'),'Continuous final 90 s',-20.6,.26))
    n=film.n*SPF
    assert all(0<=t.start<t.end<=n for t in items)
    for t,t2 in zip(items,items[1:]):
        if t.end>t2.start:
            raise ValueError((t,t2,(t.end-t2.start)/RATE))
    return items


def print_edl(name,film,folder):
    audio=takes(name,film)
    with (folder/(name+'.radio.csv')).open('w',newline='') as fp:
        w=csv.DictWriter(fp,[*asdict(audio[0]),'end_exclusive','first_frame','tc','url'])
        w.writeheader()
        for t in audio:
            f=1+t.start//SPF
            w.writerow(dict(**asdict(t),end_exclusive=t.end,first_frame=f,tc=clock(f),
                            url=SOURCES[t.source][0]))
    return audio


def _sha256(path):
    h=hashlib.sha256()
    with path.open('rb') as fp:
        for chunk in iter(lambda:fp.read(1<<20),b''):
            h.update(chunk)
    return h.hexdigest()


def fetch(folder,force=False):
    """Download and SHA-256-verify all 7 public NASA/AFJ/ALSJ archival MP3s."""
    folder=Path(folder).resolve()
    folder.mkdir(parents=True,exist_ok=True)
    for key,(url,want) in SOURCES.items():
        dst=folder/f'{key}.mp3'
        if not force and dst.is_file() and _sha256(dst)==want:
            print('OK  ',dst.name,want[:12],flush=True)
            continue
        tmp=folder/f'.{key}.mp3.part'
        req=Request(url,headers={'User-Agent':'Apollo11-Code2Video/1.0'})
        with urlopen(req,timeout=120) as resp,tmp.open('wb') as out:
            while True:
                buf=resp.read(1<<20)
                if not buf:break
                out.write(buf)
        got=_sha256(tmp)
        if got!=want:
            tmp.unlink(missing_ok=True)
            raise ValueError(f'SHA-256 mismatch for {key} ({url}): got {got}, want {want}')
        tmp.replace(dst)
        print('GET ',dst.name,got[:12],flush=True)
    return folder


def main():
    from edit import cuts, ROOT
    p=argparse.ArgumentParser(description='Export archival radio EDLs or fetch verified NASA/AFJ/ALSJ MP3s.')
    p.add_argument('--fetch',action='store_true',
                   help='Download and SHA-256-verify the 7 archival MP3s into --out')
    p.add_argument('--out',type=Path,default=None,
                   help='Output folder (defaults to out/refine/radio with --fetch, else out/refine/edit)')
    p.add_argument('--force',action='store_true',help='Re-download even when local SHA-256 matches')
    args=p.parse_args()
    if args.fetch:
        fetch(args.out or (ROOT/'out/refine/radio'),force=args.force)
        return
    folder=(args.out or (ROOT/'out/refine/edit')).resolve()
    folder.mkdir(parents=True,exist_ok=True)
    for name,film in cuts().items():
        a=print_edl(name,film,folder)
        print(name,[(t.note,round(t.start/RATE,3),round(t.end/RATE,3)) for t in a])


if __name__=='__main__':
    main()
