"""Obtain only the open science inputs for the approach fit.

No source video is inserted into the film. Full Moon and Mare tiles are
separate (extract_mare.py). The licensed originals can stay out of render bundles.
"""
from pathlib import Path
from hashlib import sha256
from urllib.request import Request, urlopen
import argparse

from extract_site import DTM, NAC
from sunrise import CDR, LIMIT
from relief import NOON_SHA

RDR = 'https://pds.lroc.im-ldi.com/data/LRO-L-LROC-5-RDR-V1.0/LROLRC_2001/'
DIRECTORY = 'NAC_DTM/APOLLO11/NAC_DTM_APOLLO11'
RAW = 'https://pds.lroc.im-ldi.com/data/LRO-L-LROC-3-CDR-V1.0/LROLRC_1004/DATA/MAP/2010169/NAC/'
RAW_NOON = 'https://pds.lroc.im-ldi.com/data/LRO-L-LROC-3-CDR-V1.0/LROLRC_1009/DATA/SCI/2011309/NAC/'
ALSJ = 'https://apollojournals.org/alsj/a11/'
NOON_START = 5064 + 20200 * 10128
NOON_BYTES = 11300 * 10128

# key: (url, sha256, byte_start_or_None, byte_length_or_None)
FILES = {
    'dtm.tif': (RDR + 'DATA/SDP/' + DIRECTORY + '.TIF', DTM, None, None),
    'ortho.tif': (RDR + 'EXTRAS/BROWSE/' + DIRECTORY + '_M150361817_50CM.TIF', NAC, None, None),
    'sun.img': (RAW + 'M131494509LC.IMG', CDR, 0, LIMIT),
    'noon.bin': (RAW_NOON + 'M175124932RC.IMG', NOON_SHA, NOON_START, NOON_BYTES),
    'land5.avi': (ALSJ + 'Apollo_11_Lunar_Landing_clipped_5min0sec_border_final_720x720.avi',
                  '4eacdfaa11462135f9ddeee521c6108608f6c3584e27b436aec1829d3dec6423', None, None),
}


def verify(path, digest, limit):
    check = sha256()
    with path.open('rb') as src:
        while limit is None or limit:
            part = src.read(2**20 if limit is None else min(limit, 2**20))
            if not part:
                break
            check.update(part)
            if limit is not None:
                limit -= len(part)
    if check.hexdigest() != digest:
        raise ValueError(f'Unexpected content: {path}')
    print(path, check.hexdigest(), flush=True)


def fetch(folder, allow):
    if allow:
        folder.mkdir(parents=True, exist_ok=True)
    for key, (url, digest, start, limit) in FILES.items():
        path = folder/key
        if not path.exists() and allow:
            headers = {'Range': f'bytes={start}-{start + limit - 1}'} if limit else {}
            temporary = path.with_suffix(path.suffix + '.part')
            left = limit
            with urlopen(Request(url, headers=headers), timeout=300) as r, temporary.open('wb') as f:
                while left is None or left:
                    b = r.read(2**20 if left is None else min(left, 2**20))
                    if not b:
                        break
                    f.write(b)
                    if left is not None:
                        left -= len(b)
            verify(temporary, digest, limit)
            temporary.replace(path)
        else:
            verify(path, digest, limit)


if __name__ == '__main__':
    opt = argparse.ArgumentParser()
    opt.add_argument('folder', type=Path)
    opt.add_argument('--fetch', action='store_true')
    a = opt.parse_args()
    fetch(a.folder, a.fetch)
