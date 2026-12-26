"""Common clock for the Blender DSKY switches and key transients."""
# First and last published frames and all switch points within each cue.
# These map authored edit frames to new edit frames, not telemetry.
CUTS={
    'I.S1':[(1,1),(38,38),(39,39),(49,66),(54,71),(89,106),(123,140)],
    'I.S2':[(1,1),(35,35),(66,74),(95,248),(98,251),(119,281),(127,302),
            (135,314),(141,323)],
}


def warp(key,x):
    knots=CUTS[key]
    if x>=knots[-1][0]:
        return x+knots[-1][1]-knots[-1][0]
    if x<=1:return x
    for (a,b),(c,d) in zip(knots,knots[1:]):
        if x<=c:return b+(d-b)*(x-a)/(c-a)
    raise ValueError(x)
