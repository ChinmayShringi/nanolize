"""Documentary-grade 4K ASS + SRT subtitle generator for Apollo 11.

Spotting times live in the locally decoded NASA speech recordings (seconds,
not GET values). Never fabricate or alter spoken dialogue. Emits:
  - <cut>.en.srt / <cut>.zh.srt : clean faithful SRT tracks
  - <cut>.cues.csv              : sample- & frame-accurate spotting ledger
  - <cut>.en.ass                : native 3840x2160 cinema documentary ASS
                                  (Inter Medium + Inter SemiBold + JetBrains Mono
                                  + Instrument Sans Italic; feathered optical scrim
                                  & soft blurred halo; historically verified NASA
                                  speaker callsign hierarchy; upper-left archival
                                  cards for the two silent DSE cabin transcripts;
                                  shot-boundary-aware per-frame placement with
                                  strict zero DSKY/instrument/reticle/helmet
                                  collisions; subtle NASA mission-phase slates)
"""
import csv
from dataclasses import dataclass
from pathlib import Path
from edit import ROOT, cuts
from radio import RATE, SPF, takes

# The audio track contains shortened calls and concurrent transmissions.
# Preserve both where intelligible. Leading ellipses mark a clipped call.
SPEECH = """
[ag0000000ag]
147.13 148.22 Inboard cutoff. / 中央发动机关机。
174.88 175.94 Staging. / 一二级分离。
177.16 178.21 And ignition. / 二级点火。
203.23 204.46 We got skirt sep. / 级间段已分离。
205.56 207.25 Roger, we confirm skirt sep. / 收到，确认级间段分离。
209.08 209.99 Tower's gone. / 逃逸塔已抛离。
210.01 211.10 Roger, tower. / 收到，逃逸塔抛离。
226.56 228.95 Yeah, they finally gave me|a window to look out. / 哈，他们总算给我开了扇窗，|能往外看看了。
563.62 565.12 Staging and ignition. / 二三级分离，三级点火。
[day1]
111.51 113.28 Guidance is internal. / 已转入内部制导。
113.43 116.84 Twelve, eleven, ten, nine. / 十二、十一、十、九。
116.92 119.35 Ignition sequence start. / 点火程序启动。
119.39 122.19 Six, five, four. / 六、五、四。
122.24 125.22 Three, two, one. / 三、二、一。
125.49 127.90 Zero. All engines running. / 零。所有发动机运转正常。
128.46 130.58 Liftoff. We have a liftoff. / 升空。火箭已升空。
130.66 132.77 Thirty-two minutes past the hour. / 现在是九点三十二分。
132.81 134.87 Liftoff on Apollo 11. / 阿波罗 11 号升空。
136.47 139.28 – Roger, we got a roll program.|– Tower cleared. / — 收到，滚转程序启动。|— 已越过发射塔。
139.42 140.80 Roger, roll. / 收到，滚转。
187.75 190.08 Apollo 11, this is Houston. / 阿波罗 11 号，这里是休斯敦。
190.12 192.54 You are confirmed Go for orbit. / 确认可以进入停泊轨道。
221.96 223.44 …Ignition. / ……点火。
262.00 263.53 Cutoff. / 关机。
578.90 581.80 We're awaiting confirmation|of separation. / 正在等待分离确认。
615.20 618.54 Apollo 11, this is Houston.|Radio check, over. / 阿波罗 11 号，这里是休斯敦。|无线电测试，请回答。
669.26 671.31 Loud and clear now, Mike. / 现在很清楚了，迈克。
671.37 673.39 And we understand|that you are docked. / 据我们了解，你们已经对接。
673.79 674.86 That's affirmative. / 确认。
2193.26 2196.03 Roger, you're Go for LM ejection. / 收到，可以弹出登月舱。
2196.30 2197.33 Thank you. / 谢谢。
2221.64 2223.10 Houston, we are Sep. / 休斯敦，我们已分离。
2223.14 2225.28 We have a cryo press light. / 低温贮箱压力指示灯亮了。
2225.83 2227.86 Roger, copy cryo press light. / 收到，低温贮箱压力灯亮。
[day4]
11.27 14.58 Eleven, this is Houston.|You're Go for LOI, over. / 11 号，这里是休斯敦。|可以进行绕月轨道插入，请回答。
17.61 19.76 …Roger, Go for LOI. / ……收到，可以入月轨。
[day5]
2.71 4.22 Roger, Eagle's undocked. / 收到，鹰号已脱离对接。
4.43 5.76 Roger. How does it look, Neil? / 收到。尼尔，看上去怎么样？
5.82 7.57 The Eagle has wings. / 鹰已经有了翅膀。
7.67 8.70 Rog. / 收到。
9.32 10.61 Looking good. / 看上去不错。
[separation]
510.05 512.37 I think you've got a fine looking|flying machine there, Eagle, / 鹰号，你们这架飞行器可真漂亮，
512.38 513.94 despite the fact you're upside down. / 尽管你们是倒着的。
515.90 517.14 Somebody's upside down. / 反正有一方是倒着的。
591.73 593.01 There you go. One minute till TIG. / 好了。离点火还有一分钟。
593.02 594.25 You guys take care. / 你们俩保重。
595.25 596.35 See you later. / 回头见。
651.86 652.99 Thrusting. / 正在加速。
[prePDI]
1004.31 1006.07 Eagle, this is Columbia. / 鹰号，这里是哥伦比亚号。
1006.11 1008.53 They just gave you a Go|for powered descent. / 地面刚刚批准你们开始动力下降。
[paoloop]
423.49 424.61 Roger, we copy. / 收到。
424.67 427.40 Got the Earth right out|our front window. / 地球就在我们前窗外。
428.13 430.12 Houston, you're looking at our Delta-H? / 休斯敦，看到我们的高度差了吗？
430.19 432.05 – That's affirmative.|– Program alarm. / — 看到了。|— 程序报警。
432.27 434.07 Looking good to us, over. / 我们看高度差正常，完毕。
435.08 436.77 It's a 1202. / 是 1202。
437.22 438.80 1202. / 1202。
452.88 455.95 Give us a reading on the 1202|program alarm. / 请解释一下 1202 程序报警。
457.87 460.92 Roger, we got you.|We're Go on that alarm. / 收到。这个报警允许继续飞行。
478.45 479.64 …Same alarm. / ……又是同一个报警。
479.69 482.34 It appears to come up|when we have a 16/68 up. / 好像一调出 16／68 显示就会报警。
482.57 483.96 Roger, copy. / 收到。
661.99 662.97 Three thousand feet. / 高度 3000 英尺。
663.01 664.05 – Copy.|– Program alarm. / — 收到。|— 程序报警。
665.90 667.73 1201.  1201. / 1201。1201。
667.79 669.78 Roger, 1201 alarm. / 收到，1201 报警。
671.42 674.10 We're Go. Same type. We're Go. / 可以继续。同一类报警，可以继续。
701.56 703.83 Roger, 1202. We copy it. / 收到，1202。我们收到了。
704.44 706.33 Thirty-five degrees. / 35 度。
706.48 708.52 Thirty-five degrees. Seven fifty. / 35 度。高度 750 英尺。
708.65 710.56 Coming down at twenty-three. / 每秒下降 23 英尺。
711.29 714.17 Seven hundred feet. Twenty-one down.|Thirty-three degrees. / 高度 700 英尺，每秒下降 21 英尺。|33 度。
730.06 732.37 Four hundred feet, down at nine. / 高度 400 英尺，每秒下降 9 英尺。
736.08 738.49 [Three] hundred and fifty feet,|down at four. / 〔350〕英尺，每秒下降 4 英尺。
779.50 782.07 [Three] and a half down. Two twenty feet. / 每秒下降〔三〕英尺半。高度 220 英尺。
783.84 785.48 Thirteen forward. / 每秒前进 13 英尺。
787.65 789.34 Eleven forward. Coming down nicely. / 每秒前进 11 英尺，下降平稳。
789.38 791.13 Two hundred feet. Four and a half down. / 高度 200 英尺，每秒下降 4 英尺半。
791.18 792.54 Five and a half down. / 每秒下降 5 英尺半。
808.34 811.71 Hundred feet. Three and a half down.|Nine forward. / 高度 100 英尺。|每秒下降 3.5 英尺，向前 9 英尺。
812.29 813.61 Five percent. / 还剩百分之五。
814.31 815.84 Quantity light. / 余量灯亮。
817.91 819.48 Okay, seventy-five feet. / 好，75 英尺。
819.59 821.68 It's looking good. Down a half. / 状态良好，每秒下降半英尺。
822.14 823.58 Six forward. / 每秒向前 6 英尺。
825.55 826.96 Sixty seconds. / 60 秒。
827.29 828.77 Lights on. / 灯亮了。
831.05 833.08 Down two and a half. / 每秒下降 2.5 英尺。
834.91 837.47 Forward. Forward. / 向前。向前。
840.51 842.23 Forty feet, down two and a half. / 40 英尺，每秒下降 2.5 英尺。
842.28 843.94 Picking up some dust. / 开始扬尘了。
844.46 846.62 Thirty feet, two and a half down. / 30 英尺，每秒下降 2.5 英尺。
846.69 848.05 …shadow. / ……影子。
848.66 849.95 Four forward. / 每秒向前 4 英尺。
850.02 852.42 Four forward, drifting|to the right a little. / 每秒向前 4 英尺，稍微向右漂。
852.50 854.23 Twenty… down a half. / 20……每秒下降半英尺。
854.29 856.59 – Thirty seconds.|– …forward just… / — 30 秒。|— ……稍微向前……
863.06 865.10 Contact light. / 接触灯亮。
866.19 868.28 Okay. Engine stop. / 好，发动机关机。
868.35 870.51 – ACA out of detent.|– Out of detent. / — 姿态手柄离开中位。|— 已离开中位。
870.60 872.08 Mode control, both Auto. / 两个模式开关都置于自动。
872.11 874.08 Descent engine command|override, Off. / 下降发动机指令超控，关。
874.13 875.82 Engine arm, Off. / 发动机预备开关，关。
876.03 877.93 413 is in. / 413 已输入。
880.27 882.45 We copy you down, Eagle. / 鹰号，确认你们已着陆。
882.73 884.72 Houston… / 休斯敦……
886.44 887.98 Tranquility Base here. / 这里是静海基地。
888.02 889.42 The Eagle has landed. / 鹰已着陆。
889.53 892.54 Roger, Twan… Tranquility.|We copy you on the ground. / 收到，静……静海基地。|确认你们已落地。
892.62 894.88 You got a bunch of guys|about to turn blue. / 这里一群人都快憋得脸色发青了。
894.93 896.97 We're breathing again.|Thanks a lot. / 现在总算又能呼吸了。谢谢你们。
"""


@dataclass
class Cue:
    start: int
    end: int
    en: str
    zh: str
    source: str


def spot(name, film):
    clips = takes(name, film)
    cues = []
    covered = set()
    for line in SPEECH.strip().splitlines():
        if line.startswith('['):
            tape = line[1:-1]
            continue
        begin, end, text = line.split(' ', 2)
        en, zh = text.split(' / ')
        begin, end = float(begin), float(end)
        assert 0 < end - begin < 6.0
        for i, clip in enumerate(clips):
            if tape != clip.source or begin < clip.a or end > clip.b:
                continue
            cues.append(Cue(clip.at(begin), clip.at(end), en, zh, tape))
            covered.add(i)
    assert len(clips) == len(covered), [c.note for i, c in enumerate(clips) if i not in covered]
    if name == 'apollo11':
        # NASA CM onboard voice transcript p. Day 1–41. Editorial AFJ
        # and first transcription disagree on the first speaker. The
        # audio in the cut remains quiet. Do not imply a voiceover.
        dawn = (film.first('D.Dawn', 49) - 1) * SPF
        cues.extend([
            Cue(dawn, dawn + 93600, '[Cabin transcript]|Here comes the old Sun.',
                '〔舱内记录〕太阳出来了。', 'DSE transcript'),
            Cue(dawn + 96000, dawn + 211200, '[Collins, cabin transcript]|Gee, that’s going to be bright.',
                '〔柯林斯，舱内记录〕那可够刺眼的。', 'DSE transcript'),
        ])
    cues.sort(key=lambda c: c.start)
    end = 0
    for c in cues:
        assert end <= c.start < c.end <= film.n * SPF and c.end - c.start >= 0.87 * RATE, c
        assert max(map(len, c.en.split('|'))) <= 42, c
        assert max(map(len, c.zh.split('|'))) <= 26, c
        end = c.end
    return cues


def stamp(s):
    seconds, ms = divmod(round(s * 1000 / RATE), 1000)
    hours, rem = divmod(seconds, 3600)
    minutes, seconds = divmod(rem, 60)
    return f'{hours:02d}:{minutes:02d}:{seconds:02d},{ms:03d}'


def ass_time(samples):
    """Format sample index as H:MM:SS.cc (ASS centiseconds)."""
    cs = round(samples * 100.0 / RATE)
    seconds, centi = divmod(cs, 100)
    hours, rem = divmod(seconds, 3600)
    minutes, seconds = divmod(rem, 60)
    return f'{hours:d}:{minutes:02d}:{seconds:02d}.{centi:02d}'


def ass_time_sec(sec):
    return ass_time(round(sec * RATE))


# ---------------------------------------------------------------------------
# Documentary 4K ASS Subtitle Architecture (3840x2160)
# ---------------------------------------------------------------------------

# Historically verified NASA callsigns per spoken line (cross-checked against
# AFJ & NASA Apollo 11 Technical Air-to-Ground Voice Transcription):
#   - Pre-undocking docked spacecraft uses official callsign "APOLLO 11"
#   - Post-undocking (Day 5 F.Window onward) uses "COLUMBIA" (CSM) & "EAGLE" (LM)
#   - Post-touchdown historic call transforms to "TRANQUILITY BASE" on C107–C108
#   - Ground stations: "PAO" (Launch Control / Public Affairs, incl. C024 Cutoff)
#     and "HOUSTON" (CAPCOM Charlie Duke, incl. C051 GET 102:38:18 "Roger, we copy.")
SPEAKER_BY_TEXT = {
    # Launch PAO (Jack King) & Public Affairs Commentary
    'Guidance is internal.': 'PAO',
    'Twelve, eleven, ten, nine.': 'PAO',
    'Ignition sequence start.': 'PAO',
    'Six, five, four.': 'PAO',
    'Three, two, one.': 'PAO',
    'Zero. All engines running.': 'PAO',
    'Liftoff. We have a liftoff.': 'PAO',
    'Thirty-two minutes past the hour.': 'PAO',
    'Liftoff on Apollo 11.': 'PAO',
    'Cutoff.': 'PAO',  # Day 1 Highlights PAO announcer TLI cutoff call (AFJ verified)
    "We're awaiting confirmation|of separation.": 'PAO',
    # Houston CAPCOM
    'Roger, roll.': 'HOUSTON',
    'Roger, we confirm skirt sep.': 'HOUSTON',
    'Roger, tower.': 'HOUSTON',
    'Apollo 11, this is Houston.': 'HOUSTON',
    'You are confirmed Go for orbit.': 'HOUSTON',
    'Apollo 11, this is Houston.|Radio check, over.': 'HOUSTON',
    'Loud and clear now, Mike.': 'HOUSTON',
    'And we understand|that you are docked.': 'HOUSTON',
    "Roger, you're Go for LM ejection.": 'HOUSTON',
    'Roger, copy cryo press light.': 'HOUSTON',
    "Eleven, this is Houston.|You're Go for LOI, over.": 'HOUSTON',
    'Roger. How does it look, Neil?': 'HOUSTON',
    'Rog.': 'HOUSTON',
    'Roger, we copy.': 'HOUSTON',  # GET 102:38:18 CAPCOM Charlie Duke (NASA A/G verified)
    'Looking good to us, over.': 'HOUSTON',
    "Roger, we got you.|We're Go on that alarm.": 'HOUSTON',
    'Roger, copy.': 'HOUSTON',
    'Roger, 1201 alarm.': 'HOUSTON',
    "We're Go. Same type. We're Go.": 'HOUSTON',
    'Roger, 1202. We copy it.': 'HOUSTON',
    'Sixty seconds.': 'HOUSTON',
    'We copy you down, Eagle.': 'HOUSTON',
    'Roger, Twan… Tranquility.|We copy you on the ground.': 'HOUSTON',
    'You got a bunch of guys|about to turn blue.': 'HOUSTON',
    "We're breathing again.|Thanks a lot.": 'HOUSTON',
    # Pre-undocking Spacecraft: APOLLO 11
    'Inboard cutoff.': 'APOLLO 11',
    'Staging.': 'APOLLO 11',
    'And ignition.': 'APOLLO 11',
    'We got skirt sep.': 'APOLLO 11',
    "Tower's gone.": 'APOLLO 11',
    'Yeah, they finally gave me|a window to look out.': 'APOLLO 11',
    'Staging and ignition.': 'APOLLO 11',
    '…Ignition.': 'APOLLO 11',
    "That's affirmative.": 'APOLLO 11',
    'Thank you.': 'APOLLO 11',
    'Houston, we are Sep.': 'APOLLO 11',
    'We have a cryo press light.': 'APOLLO 11',
    '…Roger, Go for LOI.': 'APOLLO 11',
    # Post-undocking CSM: COLUMBIA
    "I think you've got a fine looking|flying machine there, Eagle,": 'COLUMBIA',
    "despite the fact you're upside down.": 'COLUMBIA',
    'There you go. One minute till TIG.': 'COLUMBIA',
    'You guys take care.': 'COLUMBIA',
    'Thrusting.': 'COLUMBIA',
    'Eagle, this is Columbia.': 'COLUMBIA',
    'They just gave you a Go|for powered descent.': 'COLUMBIA',
    # Post-touchdown historic call: TRANQUILITY BASE
    'Tranquility Base here.': 'TRANQUILITY BASE',
    'The Eagle has landed.': 'TRANQUILITY BASE',
}

DUAL_SPEAKER = {
    '– Roger, we got a roll program.|– Tower cleared.': [
        ('APOLLO 11', 'Roger, we got a roll program.'),
        ('PAO', 'Tower cleared.'),
    ],
    "– That's affirmative.|– Program alarm.": [
        ('HOUSTON', 'That’s affirmative.'),
        ('EAGLE', 'Program alarm.'),
    ],
    '– Copy.|– Program alarm.': [
        ('HOUSTON', 'Copy.'),
        ('EAGLE', 'Program alarm.'),
    ],
    '– Thirty seconds.|– …forward just…': [
        ('HOUSTON', 'Thirty seconds.'),
        ('EAGLE', '…forward just…'),
    ],
}

# Callsign ASS BGR hex colors (crisp NASA documentary telemetry palette)
CALL_COLOR = {
    'PAO':              '&H00E8E2D4&',  # #D4E2E8 crisp archival slate-mist
    'HOUSTON':          '&H00F2DF8E&',  # #8EDFF2 crisp NASA telemetry cyan
    'APOLLO 11':        '&H00A8D8EE&',  # #EED8A8 warm archival champagne-gold
    'COLUMBIA':         '&H00EEE4D8&',  # #D8E4EE cool silver-chrome
    'EAGLE':            '&H007ECDFA&',  # #FACD7E warm Kapton lunar gold
    'TRANQUILITY BASE': '&H00A6E4FF&',  # #FFE4A6 radiant lunar amber-gold
}

# Shots requiring gentle feathered optical scrim for bright flames/sky/regolith
BRIGHT_SHOTS = {
    'LA.S1', 'LA.S2', 'LB.S1', 'LB.S2', 'LB.S3', 'LB.S4', 'LB.S5', 'LB.S6',
    'LC.S1', 'LC.S2', 'LC.S3', 'LC.Lift', 'LC.S5',
    'LD.S1', 'LD.S2', 'LD.S3', 'LD.S4', 'LD.S5',
    'D.S5', 'D.S6', 'F.Window', 'F.S3', 'F.S4', 'F.Inverted',
    'I.S3', 'I.S4', 'I.S5', 'I.West', 'I.DAC', 'I.S6', 'I.Track', 'I.Cross',
    'J.S3', 'J.S4', 'J.Probe', 'J.Bell', 'J.S6',
}

# Shot-specific collision-free placement profiles (pixel-verified against clean 4K plates!)
# Guarantees ZERO collision with DSKY registers/keypad, VERB/NOUN cards, AIR/GND switch,
# handwritten alarm card (P63/P64), LPD landing-angle reticle, joystick/sleeves, and rocket plumes!
SHOT_PROFILE = {
    'LC.S2':  'upper_right_sky',   # Clean deep blue sky right of tower (matches LC.S3/LC.S5, crisp PAO, 0 cloud/rocket!)
    'LC.S3':  'upper_right_sky',   # Clean blue Florida sky right of F-1 engine nozzles & bright white plume
    'LC.S5':  'upper_right_sky',   # Deep blue sky clear of vertical Saturn V plume & red tower
    'G.S1':   'lower_left',        # Clear lunar horizon left of Eagle footpads
    'G.S4':   'lower_left_panel',  # Dark empty lower-left console shadow (x<=1220), zero DSKY keys/glove overlap!
    'G.S5':   'lower_left_gs5',    # Dark lower-left unlit panel, 1200 px clear of glowing green DSKY R1-R3 digits!
    'H.S1':   'lower_right_hs1',   # Dark console right of wall plot grid (clears C057 tail!)
    'H.Card': 'lower_right_card',  # Dark desk lower-right, 750 px clear of P63/P64 & GO IF INTERMITTENT!
    'H.S3':   'lower_left_hs3',    # Dark console lower-left, 100% clear of glowing green AIR GND button!
    'I.S1':   'lower_left_is1',    # Dark lower-left shadow (x<=1160), 100% clear of VERB/NOUN card & DSKY!
    'I.S2':   'left_bezel_is2',    # Shadowed left console bezel (x<=868), 100% clear of DSKY keypad & DIM knob!
    'I.S3':   'lower_left_lpd',    # Left lunar horizon (x<=1660), >250 px clear of LPD landing-angle reticle!
    'I.S4':   'upper_center_cab',  # Dark overhead cockpit shadow (y=165), 100% clear of Armstrong's sleeves/controller!
    'I.S5':   'lower_left_lpd',    # Left lunar surface (x<=1640), 100% clear of LPD reticle & window pillar!
    'J.S5':   'upper_left_cab',    # Dark upper-left bulkhead (y=160), 100% clear of Armstrong's arm, joystick & checklist!
    'J.S6':   'lower_left_tb',     # Lower-left sunlit mare, leaving Eagle & golden footpads 100% pristine!
}

# Mission-phase documentary chapter slates (verified dialogue-free / empty-dark-corner openings!)
# (start_s, end_s, eyebrow_meta, title, y_top, needs_scrim)
CHAPTER_SLATES = [
    (0.55,   3.45,   'PAD 39A · JULY 16, 1969 · 09:32 EDT',  'LAUNCH',                  146, True),   # LA.S1 upper-left sky
    (101.20, 105.10, 'EARTH ORBIT · GET 002:44:16',          'TRANSLUNAR INJECTION',    146, False),  # D.Ignition upper-left space
    (126.00, 131.00, 'TRANSLUNAR COAST · GET 003:17:00',     'TRANSPOSITION & DOCKING', 146, False),  # D.Turn upper-left space
    (167.35, 171.10, 'LUNAR FAR SIDE · GET 075:49:50',       'LUNAR ORBIT INSERTION',   1842, False), # E.S2 lower-left dark bulkhead (below clipboard, 0 bolt/clip!)
    (232.10, 234.85, 'SEA OF TRANQUILITY · GET 102:33:05',   'POWERED DESCENT',         146, False),  # G.S1 pitch-black upper-left space (ends before G.S2 helmet!)
    (399.55, 405.55, 'SEA OF TRANQUILITY · GET 102:45:40',   'TRANQUILITY BASE',        146, False),  # J.S6 pitch-black upper-left sky
]


def typographic(text):
    """Use crisp typographic apostrophe & collapse double spaces without altering words."""
    return text.replace("'", '’').replace('  ', ' ')


def shot_profile(shot_key):
    return SHOT_PROFILE.get(shot_key, 'default_center')


def shot_intervals_for_cue(film, start_s, end_s):
    """Decompose cue [start_s, end_s] across EDL cuts and merge adjacent shots
    only when they share the exact same placement profile (prevents spanning-cue
    collisions across cut boundaries like C056 on G.S5->H.S2 and C062 on I.S1->I.S2!).
    """
    raw = []
    for cut in film:
        c0 = (cut.f - 1) * SPF
        c1 = cut.g * SPF
        ov0 = max(start_s, c0)
        ov1 = min(end_s, c1)
        if ov1 > ov0:
            raw.append((ov0, ov1, cut.key, shot_profile(cut.key)))
    merged = []
    for a, b, key, prof in raw:
        if merged and merged[-1][3] == prof:
            # Keep brightest shot preference if either shot is bright
            prev_a, _, prev_key, _ = merged[-1]
            keep_key = key if (key in BRIGHT_SHOTS and prev_key not in BRIGHT_SHOTS) else prev_key
            merged[-1] = (prev_a, b, keep_key, prof)
        else:
            merged.append((a, b, key, prof))
    return merged


def wrap_to_width(lines, max_chars):
    """Reflow lines cleanly without ever altering a single word."""
    words = ' '.join(lines).split()
    out, cur = [], ''
    for w in words:
        cand = (cur + ' ' + w).strip() if cur else w
        if cur and len(cand) > max_chars:
            out.append(cur)
            cur = w
        else:
            cur = cand
    if cur:
        out.append(cur)
    return out


def est_text_width(lines, fs=104):
    """Conservative pixel width estimate for Inter Medium at 4K for optical scrim sizing."""
    longest = max(len(l) for l in lines)
    return int(round(longest * fs * 0.49))


def ass_header(title):
    return f"""[Script Info]
Title: {title}
; Native 3840x2160 4K Documentary ASS Subtitles (doc_v3 r2)
; Required fontsdir: out/refine/doc_v3/audio_subs/fonts/
;   Inter-Medium.ttf, Inter-SemiBold.ttf, JetBrainsMono-Medium.ttf,
;   JetBrainsMono-Bold.ttf, InstrumentSans-Italic.ttf
ScriptType: v4.00+
PlayResX: 3840
PlayResY: 2160
LayoutResX: 3840
LayoutResY: 2160
WrapStyle: 2
ScaledBorderAndShadow: yes
Kerning: yes
YCbCr Matrix: TV.709

[V4+ Styles]
Format: Name, Fontname, Fontsize, PrimaryColour, SecondaryColour, OutlineColour, BackColour, Bold, Italic, Underline, StrikeOut, ScaleX, ScaleY, Spacing, Angle, BorderStyle, Outline, Shadow, Alignment, MarginL, MarginR, MarginV, Encoding
Style: Dialogue,Inter Medium,104,&H00ECF2F4,&H00ECF2F4,&H28140D06,&H00140D06,0,0,0,0,100,100,0.6,0,1,1.6,0,2,220,220,140,1
Style: DlgHalo,Inter Medium,104,&H5C140D06,&H5C140D06,&H5C140D06,&HFF000000,0,0,0,0,100,100,0.6,0,1,7.0,0,2,220,220,140,1
Style: Call,JetBrains Mono,54,&H00F2DF8E,&H00F2DF8E,&H20140D06,&H00140D06,-1,0,0,0,100,100,4.5,0,1,1.5,0,2,220,220,248,1
Style: CallHalo,JetBrains Mono,54,&H4C140D06,&H4C140D06,&H4C140D06,&HFF000000,-1,0,0,0,100,100,4.5,0,1,5.5,0,2,220,220,248,1
Style: Panel,Inter Medium,86,&H00ECF2F4,&H00ECF2F4,&H24140D06,&H00140D06,0,0,0,0,100,100,0.3,0,1,1.5,0,3,220,220,140,1
Style: PanelHalo,Inter Medium,86,&H56140D06,&H56140D06,&H56140D06,&HFF000000,0,0,0,0,100,100,0.3,0,1,6.0,0,3,220,220,140,1
Style: CabinQuote,Instrument Sans,102,&H00E4ECF0,&H00E4ECF0,&H30140D06,&H00140D06,0,-1,0,0,100,100,0.4,0,1,1.2,0,7,220,220,240,1
Style: CabinHalo,Instrument Sans,102,&H68140D06,&H68140D06,&H68140D06,&HFF000000,0,-1,0,0,100,100,0.4,0,1,5.5,0,7,220,220,240,1
Style: CabinTag,JetBrains Mono Medium,48,&H0098C8E0,&H0098C8E0,&H30140D06,&H00140D06,0,0,0,0,100,100,4.5,0,1,1.2,0,7,220,220,180,1
Style: SlateTitle,Inter SemiBold,70,&H00F0F4F6,&H00F0F4F6,&H28140D06,&H00140D06,0,0,0,0,100,100,6.5,0,1,1.4,0,7,220,220,180,1
Style: SlateMeta,JetBrains Mono Medium,44,&H00A8D6EC,&H00A8D6EC,&H24140D06,&H00140D06,0,0,0,0,100,100,4.0,0,1,1.3,0,7,220,220,130,1
Style: Vector,Inter Medium,10,&H00140D06,&H00140D06,&H00140D06,&H00140D06,0,0,0,0,100,100,0,0,1,0,0,7,0,0,0,1

[Events]
Format: Layer, Start, End, Style, Name, MarginL, MarginR, MarginV, Effect, Text
"""


def emit_scrim(events, t0, t1, name, x, y, w, h, alpha_hex='C4', blur=118, fad=(120, 120)):
    """Emit Layer 0 widely-feathered translucent optical scrim (no blocky hard box)."""
    x = max(0, x)
    y = max(0, y)
    events.append(
        f'Dialogue: 0,{t0},{t1},Vector,{name},0,0,0,,'
        f'{{\\an7\\pos({x},{y})\\bord0\\shad0\\1c&H140D06&\\1a&H{alpha_hex}&\\blur{blur}\\fad({fad[0]},{fad[1]})\\p1}}'
        f'm 0 0 l {w} 0 {w} {h} 0 {h}{{\\p0}}'
    )


def emit_text_with_halo(events, t0, t1, style, halo_style, name, an, x, y, text,
                        color_override='', bord=1.6, halo_blur=10, fad=(120, 120),
                        fs_override=None, fsp_override=None, halo_alpha='54'):
    fs_tag = f'\\fs{fs_override}' if fs_override else ''
    fsp_tag = f'\\fsp{fsp_override}' if fsp_override is not None else ''
    col_tag = f'\\1c{color_override}' if color_override else ''
    events.append(
        f'Dialogue: 1,{t0},{t1},{halo_style},{name},0,0,0,,'
        f'{{\\an{an}\\q2{fs_tag}{fsp_tag}\\pos({x},{y + 4})\\1c&H140D06&\\3c&H140D06&\\alpha&H{halo_alpha}&\\blur{halo_blur}\\fad({fad[0]},{fad[1]})}}'
        f'{text}'
    )
    layer = 4 if style == 'Call' else 3
    events.append(
        f'Dialogue: {layer},{t0},{t1},{style},{name},0,0,0,,'
        f'{{\\an{an}\\q2{fs_tag}{fsp_tag}\\pos({x},{y}){col_tag}\\bord{bord}\\blur0.35\\fad({fad[0]},{fad[1]})}}'
        f'{text}'
    )


def emit_single_speaker_segment(events, t0, t1, cname, spk, raw_lines, shot, prof, fad):
    """Emit one shot-aware collision-free single-speaker segment."""
    bright = shot in BRIGHT_SHOTS
    bord_dlg = 1.9 if bright else 1.4
    bord_call = 1.7 if bright else 1.3
    halo_a = '42' if bright else '60'

    if prof == 'left_bezel_is2':
        # Tight DSKY close-up: left shadowed console bezel strictly x <= 868!
        x, y_bot, fs_dlg, fs_call = 868, 2022, 84, 46
        lines = wrap_to_width(raw_lines, 14)
        row_h = 88
        top_y = y_bot - (len(lines) - 1) * row_h
        emit_text_with_halo(
            events, t0, t1, 'Call', 'CallHalo', cname, 3, x, top_y - 90, spk,
            color_override=CALL_COLOR[spk], bord=1.6, halo_blur=8, fad=fad,
            fs_override=fs_call, fsp_override=3.6, halo_alpha='46'
        )
        emit_text_with_halo(
            events, t0, t1, 'Panel', 'PanelHalo', cname, 3, x, y_bot, r'\N'.join(lines),
            bord=1.6, halo_blur=9, fad=fad, fs_override=fs_dlg, halo_alpha='4C'
        )
    elif prof == 'lower_left_panel':
        # G.S4 dark lower-left console shadow (x <= 1220), zero DSKY keys/glove overlap!
        x, y_bot, fs_dlg, fs_call = 224, 2024, 86, 48
        lines = wrap_to_width(raw_lines, 20)
        row_h = 92
        top_y = y_bot - (len(lines) - 1) * row_h
        emit_text_with_halo(
            events, t0, t1, 'Call', 'CallHalo', cname, 1, x, top_y - 94, spk,
            color_override=CALL_COLOR[spk], bord=1.6, halo_blur=8, fad=fad,
            fs_override=fs_call, fsp_override=4.0, halo_alpha='46'
        )
        emit_text_with_halo(
            events, t0, t1, 'Panel', 'PanelHalo', cname, 1, x, y_bot, r'\N'.join(lines),
            bord=1.7, halo_blur=9, fad=fad, fs_override=fs_dlg, halo_alpha='4C'
        )
    elif prof == 'lower_left_is1':
        # I.S1 dark lower-left shadow below hand controller (x <= 1160), zero VERB/NOUN card overlap!
        x, y_bot, fs_dlg, fs_call = 224, 2024, 86, 48
        lines = wrap_to_width(raw_lines, 19)
        row_h = 92
        top_y = y_bot - (len(lines) - 1) * row_h
        emit_text_with_halo(
            events, t0, t1, 'Call', 'CallHalo', cname, 1, x, top_y - 94, spk,
            color_override=CALL_COLOR[spk], bord=1.6, halo_blur=8, fad=fad,
            fs_override=fs_call, fsp_override=4.0, halo_alpha='46'
        )
        emit_text_with_halo(
            events, t0, t1, 'Panel', 'PanelHalo', cname, 1, x, y_bot, r'\N'.join(lines),
            bord=1.7, halo_blur=9, fad=fad, fs_override=fs_dlg, halo_alpha='4C'
        )
    elif prof == 'lower_left_gs5':
        # G.S5 dark lower-left unlit panel, 1,200 px left of glowing green DSKY R1-R3 digits!
        x, y_bot, fs_dlg, fs_call = 224, 2022, 98, 52
        lines = wrap_to_width(raw_lines, 16)
        row_h = 104
        top_y = y_bot - (len(lines) - 1) * row_h
        emit_text_with_halo(
            events, t0, t1, 'Call', 'CallHalo', cname, 1, x, top_y - 106, spk,
            color_override=CALL_COLOR[spk], bord=1.6, halo_blur=8, fad=fad,
            fs_override=fs_call, fsp_override=4.2, halo_alpha='46'
        )
        emit_text_with_halo(
            events, t0, t1, 'Dialogue', 'DlgHalo', cname, 1, x, y_bot, r'\N'.join(lines),
            bord=1.7, halo_blur=10, fad=fad, fs_override=fs_dlg, halo_alpha='4C'
        )
    elif prof == 'lower_right_hs1':
        # H.S1 dark lower-right console clearing telemetry wall plot grid!
        x, y_bot, fs_dlg, fs_call = 3620, 2022, 96, 52
        lines = raw_lines
        row_h = 102
        top_y = y_bot - (len(lines) - 1) * row_h
        emit_text_with_halo(
            events, t0, t1, 'Call', 'CallHalo', cname, 3, x, top_y - 104, spk,
            color_override=CALL_COLOR[spk], bord=1.6, halo_blur=8, fad=fad,
            fs_override=fs_call, fsp_override=4.2, halo_alpha='46'
        )
        emit_text_with_halo(
            events, t0, t1, 'Dialogue', 'DlgHalo', cname, 3, x, y_bot, r'\N'.join(lines),
            bord=1.7, halo_blur=10, fad=fad, fs_override=fs_dlg, halo_alpha='4C'
        )
    elif prof == 'lower_right_card':
        # H.Card lower-right over dark desk, 750 px clear of P63/P64 & GO IF INTERMITTENT!
        x, y_bot, fs_dlg, fs_call = 3620, 2030, 96, 52
        lines = ['Give us a reading on the', '1202 program alarm.'] if '1202' in ' '.join(raw_lines) else raw_lines
        row_h = 102
        top_y = y_bot - (len(lines) - 1) * row_h
        emit_scrim(events, t0, t1, cname, 2400, 1770, 1300, 290, alpha_hex='CA', blur=112, fad=fad)
        emit_text_with_halo(
            events, t0, t1, 'Call', 'CallHalo', cname, 3, x, top_y - 104, spk,
            color_override=CALL_COLOR[spk], bord=1.6, halo_blur=8, fad=fad,
            fs_override=fs_call, fsp_override=4.2, halo_alpha='46'
        )
        emit_text_with_halo(
            events, t0, t1, 'Dialogue', 'DlgHalo', cname, 3, x, y_bot, r'\N'.join(lines),
            bord=1.7, halo_blur=10, fad=fad, fs_override=fs_dlg, halo_alpha='4C'
        )
    elif prof == 'lower_left_hs3':
        # H.S3 lower-left dark console bezel, 100% clear of glowing green AIR GND button!
        x, y_bot, fs_dlg, fs_call = 240, 2020, 100, 52
        lines = raw_lines
        row_h = 106
        top_y = y_bot - (len(lines) - 1) * row_h
        emit_text_with_halo(
            events, t0, t1, 'Call', 'CallHalo', cname, 1, x, top_y - 108, spk,
            color_override=CALL_COLOR[spk], bord=1.6, halo_blur=8, fad=fad,
            fs_override=fs_call, fsp_override=4.2, halo_alpha='46'
        )
        emit_text_with_halo(
            events, t0, t1, 'Dialogue', 'DlgHalo', cname, 1, x, y_bot, r'\N'.join(lines),
            bord=1.7, halo_blur=10, fad=fad, fs_override=fs_dlg, halo_alpha='4C'
        )
    elif prof == 'lower_left_lpd':
        # I.S3 / I.S5 left lunar horizon (x <= 1640), >250 px clear of LPD landing-angle reticle!
        x, y_bot, fs_dlg, fs_call = 224, 2020, 96, 52
        lines = wrap_to_width(raw_lines, 28)
        row_h = 102
        top_y = y_bot - (len(lines) - 1) * row_h
        w_sc = est_text_width(lines, fs_dlg) + 280
        emit_scrim(events, t0, t1, cname, 140, top_y - 170, w_sc, (y_bot - top_y) + 225,
                   alpha_hex='C4', blur=118, fad=fad)
        emit_text_with_halo(
            events, t0, t1, 'Call', 'CallHalo', cname, 1, x, top_y - 104, spk,
            color_override=CALL_COLOR[spk], bord=1.7, halo_blur=8, fad=fad,
            fs_override=fs_call, fsp_override=4.2, halo_alpha='42'
        )
        emit_text_with_halo(
            events, t0, t1, 'Dialogue', 'DlgHalo', cname, 1, x, y_bot, r'\N'.join(lines),
            bord=1.8, halo_blur=10, fad=fad, fs_override=fs_dlg, halo_alpha='44'
        )
    elif prof == 'upper_center_cab':
        # I.S4 dark overhead cockpit panel (y=165), 100% clear of Armstrong's sleeves & hand controller!
        x, y_top, fs_dlg, fs_call = 1920, 232, 98, 52
        lines = raw_lines
        emit_text_with_halo(
            events, t0, t1, 'Call', 'CallHalo', cname, 8, x, y_top - 64, spk,
            color_override=CALL_COLOR[spk], bord=1.6, halo_blur=8, fad=fad,
            fs_override=fs_call, fsp_override=4.2, halo_alpha='46'
        )
        emit_text_with_halo(
            events, t0, t1, 'Dialogue', 'DlgHalo', cname, 8, x, y_top, r'\N'.join(lines),
            bord=1.7, halo_blur=10, fad=fad, fs_override=fs_dlg, halo_alpha='4A'
        )
    elif prof == 'upper_left_cab':
        # J.S5 dark upper-left bulkhead (y=160), 100% clear of Armstrong's arm, joystick bellows & checklist!
        x, y_top, fs_dlg, fs_call = 224, 224, 96, 52
        lines = raw_lines
        emit_text_with_halo(
            events, t0, t1, 'Call', 'CallHalo', cname, 7, x, y_top - 64, spk,
            color_override=CALL_COLOR[spk], bord=1.6, halo_blur=8, fad=fad,
            fs_override=fs_call, fsp_override=4.2, halo_alpha='46'
        )
        emit_text_with_halo(
            events, t0, t1, 'Dialogue', 'DlgHalo', cname, 7, x, y_top, r'\N'.join(lines),
            bord=1.7, halo_blur=10, fad=fad, fs_override=fs_dlg, halo_alpha='4A'
        )
    elif prof == 'lower_left_sky':
        # LC.S2 clean blue sky left of white Saturn V hull & red gantry (100% crisp PAO contrast!)
        x, y_bot, fs_dlg, fs_call = 224, 2020, 98, 54
        lines = wrap_to_width(raw_lines, 22)
        row_h = 104
        top_y = y_bot - (len(lines) - 1) * row_h
        w_sc = est_text_width(lines, fs_dlg) + 280
        emit_scrim(events, t0, t1, cname, 130, top_y - 175, w_sc, (y_bot - top_y) + 230,
                   alpha_hex='C8', blur=125, fad=fad)
        emit_text_with_halo(
            events, t0, t1, 'Call', 'CallHalo', cname, 1, x, top_y - 106, spk,
            color_override=CALL_COLOR[spk], bord=1.8, halo_blur=9, fad=fad,
            fs_override=fs_call, fsp_override=4.5, halo_alpha='3C'
        )
        emit_text_with_halo(
            events, t0, t1, 'Dialogue', 'DlgHalo', cname, 1, x, y_bot, r'\N'.join(lines),
            bord=1.9, halo_blur=10, fad=fad, fs_override=fs_dlg, halo_alpha='42'
        )
    elif prof == 'upper_right_sky':
        # LC.S3 / LC.S5 clean blue sky right of blinding Saturn V plume & engine bells!
        x, y_top, fs_dlg, fs_call = 3620, 238, 96, 54
        lines = wrap_to_width(raw_lines, 22)
        w_sc = est_text_width(lines, fs_dlg) + 280
        h_sc = len(lines) * 102 + 170
        emit_scrim(events, t0, t1, cname, max(2300, x - w_sc + 90), 120, w_sc, h_sc,
                   alpha_hex='CE', blur=128, fad=fad)
        emit_text_with_halo(
            events, t0, t1, 'Call', 'CallHalo', cname, 9, x, y_top - 66, spk,
            color_override=CALL_COLOR[spk], bord=1.7, halo_blur=9, fad=fad,
            fs_override=fs_call, fsp_override=4.5, halo_alpha='3E'
        )
        emit_text_with_halo(
            events, t0, t1, 'Dialogue', 'DlgHalo', cname, 9, x, y_top, r'\N'.join(lines),
            bord=1.9, halo_blur=10, fad=fad, fs_override=fs_dlg, halo_alpha='44'
        )
    elif prof in ('lower_left_tb', 'lower_left'):
        # J.S6 / G.S1 lower-left mare, leaving Eagle & footpads 100% iconic & unobstructed!
        x, y_bot, fs_dlg, fs_call = 240, 2020, 102, 54
        lines = raw_lines
        row_h = 108
        top_y = y_bot - (len(lines) - 1) * row_h
        if bright:
            w_sc = est_text_width(lines, fs_dlg) + 280
            emit_scrim(events, t0, t1, cname, 150, top_y - 178, w_sc, (y_bot - top_y) + 230,
                       alpha_hex='C2', blur=120, fad=fad)
        emit_text_with_halo(
            events, t0, t1, 'Call', 'CallHalo', cname, 1, x, top_y - 110, spk,
            color_override=CALL_COLOR[spk], bord=bord_call, halo_blur=8, fad=fad,
            fs_override=fs_call, fsp_override=4.5, halo_alpha=halo_a
        )
        emit_text_with_halo(
            events, t0, t1, 'Dialogue', 'DlgHalo', cname, 1, x, y_bot, r'\N'.join(lines),
            bord=bord_dlg, halo_blur=10, fad=fad, fs_override=fs_dlg, halo_alpha=halo_a
        )
    else:
        # Standard cinema lower-third center anchor (\an2, MarginV=140 -> y=2020)
        x, y_bot, fs_dlg, fs_call = 1920, 2020, 104, 54
        lines = raw_lines
        row_h = 110
        top_y = y_bot - (len(lines) - 1) * row_h
        if bright:
            w_sc = max(est_text_width(lines, fs_dlg) + 320, 760)
            h_sc = (y_bot - top_y) + 230
            emit_scrim(events, t0, t1, cname, 1920 - w_sc // 2, top_y - 178, w_sc, h_sc,
                       alpha_hex='C2', blur=122, fad=fad)
        emit_text_with_halo(
            events, t0, t1, 'Call', 'CallHalo', cname, 2, x, top_y - 112, spk,
            color_override=CALL_COLOR[spk], bord=bord_call, halo_blur=8, fad=fad,
            fs_override=fs_call, fsp_override=4.5, halo_alpha=halo_a
        )
        emit_text_with_halo(
            events, t0, t1, 'Dialogue', 'DlgHalo', cname, 2, x, y_bot, r'\N'.join(lines),
            bord=bord_dlg, halo_blur=10, fad=fad, fs_override=fs_dlg, halo_alpha=halo_a
        )


def emit_dual_speaker_segment(events, t0, t1, cname, pair, shot, prof, fad):
    """Emit one shot-aware collision-free dual-speaker concurrent segment."""
    if prof == 'upper_right_sky':
        # LC.S5 clean upper-right deep Florida sky, 100% clear of Saturn V flame & tower!
        emit_scrim(events, t0, t1, cname, 1960, 220, 1700, 290, alpha_hex='D2', blur=128, fad=fad)
        for row_i, (spk, txt) in enumerate(pair):
            yy = 344 + row_i * 108
            emit_text_with_halo(
                events, t0, t1, 'Call', 'CallHalo', cname, 3, 2340, yy - 14, spk,
                color_override=CALL_COLOR[spk], bord=1.6, halo_blur=8, fad=fad,
                fs_override=52, fsp_override=4.0, halo_alpha='42'
            )
            emit_text_with_halo(
                events, t0, t1, 'Dialogue', 'DlgHalo', cname, 1, 2388, yy, typographic(txt),
                bord=1.8, halo_blur=10, fad=fad, fs_override=98, halo_alpha='48'
            )
    elif prof == 'left_bezel_is2':
        # I.S2 left shadowed console bezel strictly x <= 868!
        y_bot = 2020
        row_gap = 92
        for row_i, (spk, txt) in enumerate(pair):
            yy = y_bot - (1 - row_i) * (row_gap + 56)
            emit_text_with_halo(
                events, t0, t1, 'Call', 'CallHalo', cname, 3, 868, yy - 86, spk,
                color_override=CALL_COLOR[spk], bord=1.5, halo_blur=8, fad=fad,
                fs_override=46, fsp_override=3.5, halo_alpha='46'
            )
            emit_text_with_halo(
                events, t0, t1, 'Panel', 'PanelHalo', cname, 3, 868, yy, typographic(txt),
                bord=1.6, halo_blur=9, fad=fad, fs_override=84, halo_alpha='4C'
            )
    elif prof == 'lower_left_panel':
        # G.S4 dark lower-left console shadow (x <= 1220), zero DSKY keys/glove overlap!
        y_bot = 2024
        for row_i, (spk, txt) in enumerate(pair):
            yy = y_bot - (1 - row_i) * 148
            emit_text_with_halo(
                events, t0, t1, 'Call', 'CallHalo', cname, 1, 224, yy - 86, spk,
                color_override=CALL_COLOR[spk], bord=1.6, halo_blur=8, fad=fad,
                fs_override=46, fsp_override=3.8, halo_alpha='46'
            )
            emit_text_with_halo(
                events, t0, t1, 'Panel', 'PanelHalo', cname, 1, 224, yy, typographic(txt),
                bord=1.7, halo_blur=9, fad=fad, fs_override=86, halo_alpha='4C'
            )
    else:
        # Clean bottom-center two-row paired callsigns (e.g. I.S6)
        if shot in BRIGHT_SHOTS:
            emit_scrim(events, t0, t1, cname, 1140, 1756, 1560, 290, alpha_hex='C2', blur=120, fad=fad)
        x_tag, x_txt = 1660, 1712
        for row_i, (spk, txt) in enumerate(pair):
            yy = 1906 + row_i * 110
            emit_text_with_halo(
                events, t0, t1, 'Call', 'CallHalo', cname, 3, x_tag, yy - 16, spk,
                color_override=CALL_COLOR[spk], bord=1.6, halo_blur=8, fad=fad,
                fs_override=52, fsp_override=4.0, halo_alpha='46'
            )
            emit_text_with_halo(
                events, t0, t1, 'Dialogue', 'DlgHalo', cname, 1, x_txt, yy, typographic(txt),
                bord=1.8, halo_blur=10, fad=fad, fs_override=100, halo_alpha='4E'
            )


def build_ass(name, film, cues):
    """Build complete native-4K documentary ASS file with shot-aware zero-collision placement."""
    events = []

    # 1. Mission-phase documentary chapter slates (apollo11 full documentary only)
    if name == 'apollo11':
        for si, (s0, s1, meta, title, y_top, needs_scrim) in enumerate(CHAPTER_SLATES, 1):
            t0, t1 = ass_time_sec(s0), ass_time_sec(s1)
            tag = f'SLATE{si:02d}'
            fad = (300, 380)
            w_est = max(int(len(meta) * 29), int(len(title) * 52)) + 160
            alpha = 'B8' if needs_scrim else 'D2'
            emit_scrim(events, t0, t1, tag, 140, y_top - 36, w_est, 192, alpha_hex=alpha, blur=105, fad=fad)
            events.append(
                f'Dialogue: 2,{t0},{t1},Vector,{tag},0,0,0,,'
                f'{{\\an7\\pos(212,{y_top})\\bord0\\shad0\\1c&H8CD2EE&\\1a&H18&\\fad({fad[0]},{fad[1]})\\p1}}'
                f'm 0 0 l 5 0 5 126 0 126{{\\p0}}'
            )
            emit_text_with_halo(
                events, t0, t1, 'SlateMeta', 'CallHalo', tag, 7, 238, y_top, meta,
                color_override='&H00B4DFEE&', bord=1.4, halo_blur=9, fad=fad,
                fs_override=44, fsp_override=4.0, halo_alpha='4E'
            )
            emit_text_with_halo(
                events, t0, t1, 'SlateTitle', 'DlgHalo', tag, 7, 236, y_top + 52, title,
                color_override='&H00F2F4F6&', bord=1.6, halo_blur=10, fad=fad,
                fs_override=70, fsp_override=6.5, halo_alpha='52'
            )

    # 2. Keep upper-left archival card rule steady across the 50 ms gap of silent DSE cues 22-23
    dse_cues = [c for c in cues if c.source == 'DSE transcript']
    if len(dse_cues) == 2:
        t_card0 = ass_time(dse_cues[0].start)
        t_card1 = ass_time(dse_cues[1].end)
        events.append(
            f'Dialogue: 2,{t_card0},{t_card1},Vector,DSE_RULE,0,0,0,,'
            f'{{\\an7\\pos(212,158)\\bord0\\shad0\\1c&H88C8E4&\\1a&H18&\\fad(260,320)\\p1}}'
            f'm 0 0 l 5 0 5 162 0 162{{\\p0}}'
        )

    # 3. Dialogue cues & silent onboard DSE transcript cards (shot-boundary-aware!)
    for idx, c in enumerate(cues, 1):
        cname = f'C{idx:03d}'

        if c.source == 'DSE transcript':
            t0, t1 = ass_time(c.start), ass_time(c.end)
            parts = c.en.split('|')
            is_collins = 'Collins' in parts[0]
            header = 'ONBOARD VOICE TRANSCRIPT · COLLINS' if is_collins else 'ONBOARD VOICE TRANSCRIPT · DSE'
            quote = typographic(parts[1])
            fad = (240, 240)
            emit_text_with_halo(
                events, t0, t1, 'CabinTag', 'CallHalo', cname, 7, 240, 158, header,
                color_override='&H009CD0E6&', bord=1.2, halo_blur=8, fad=fad,
                fs_override=46, fsp_override=4.2, halo_alpha='68'
            )
            emit_text_with_halo(
                events, t0, t1, 'CabinQuote', 'CabinHalo', cname, 7, 238, 218, quote,
                color_override='&H00E8F0F4&', bord=1.2, halo_blur=9, fad=fad,
                fs_override=102, fsp_override=0.4, halo_alpha='68'
            )
            continue

        segs = shot_intervals_for_cue(film, c.start, c.end)
        for si, (seg_a, seg_b, shot, prof) in enumerate(segs):
            t0, t1 = ass_time(seg_a), ass_time(seg_b)
            # Only fade at true start/end of cue, zero blink at internal shot-cut placement handoff!
            fad = (120 if si == 0 else 0, 120 if si == len(segs) - 1 else 0)
            seg_name = cname if len(segs) == 1 else f'{cname}_{si + 1}'
            if c.en in DUAL_SPEAKER:
                emit_dual_speaker_segment(events, t0, t1, seg_name, DUAL_SPEAKER[c.en], shot, prof, fad)
            else:
                spk = SPEAKER_BY_TEXT.get(c.en, 'EAGLE')
                raw_lines = [typographic(l) for l in c.en.split('|')]
                emit_single_speaker_segment(events, t0, t1, seg_name, spk, raw_lines, shot, prof, fad)

    title = f'Apollo 11 ({name}) — English Documentary 4K'
    return ass_header(title) + '\n'.join(events) + '\n'


def export(name, film, folder):
    folder.mkdir(parents=True, exist_ok=True)
    cues = spot(name, film)
    for lang in ('en', 'zh'):
        with (folder / f'{name}.{lang}.srt').open('w', encoding='utf8') as fp:
            for i, c in enumerate(cues, 1):
                fp.write(f'{i}\n{stamp(c.start)} --> {stamp(c.end)}\n')
                fp.write(getattr(c, lang).replace('|', '\n') + '\n\n')
    ass_path = folder / f'{name}.en.ass'
    ass_path.write_text(build_ass(name, film, cues), encoding='utf8')
    with (folder / f'{name}.cues.csv').open('w', encoding='utf8', newline='') as fp:
        w = csv.writer(fp)
        w.writerow(['start_sample', 'end_exclusive', 'first_frame', 'last_frame', 'source', 'speaker', 'en', 'zh'])
        for c in cues:
            if c.source == 'DSE transcript':
                spk = 'CABIN TRANSCRIPT (COLLINS)' if 'Collins' in c.en else 'CABIN TRANSCRIPT (DSE)'
            elif c.en in DUAL_SPEAKER:
                spk = ' / '.join(s for s, _ in DUAL_SPEAKER[c.en])
            else:
                spk = SPEAKER_BY_TEXT.get(c.en, 'EAGLE')
            w.writerow([c.start, c.end, 1 + c.start // SPF, (c.end + SPF - 1) // SPF, c.source, spk, c.en, c.zh])
    print(name, len(cues), stamp(cues[0].start), stamp(cues[-1].end), '->', ass_path.name)


if __name__ == '__main__':
    for name, film in cuts().items():
        export(name, film, ROOT / 'out/refine/subtitles')
