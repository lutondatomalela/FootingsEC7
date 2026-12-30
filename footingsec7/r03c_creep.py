"""Separate sustained stress screening from the EC2 loading-age correction."""
from math import exp, isfinite


def creep_review(qp_MPa, fck_MPa, *, loading_MPa=None, fck_at_loading_MPa=None):
    """Compression magnitudes, NP EN 1992-1-1:2010 7.2(3), 3.1.4(4).

    Never infer loading stress or early strength from a QP envelope.
    The returned multiplier applies to the ultimate creep coefficient only.
    """
    def positive(value, zero=False):
        if (isinstance(value,bool) or not isinstance(value,(int,float))
                or not isfinite(value) or value<0 or (not zero and value==0)):
            raise ValueError('Invalid stress or strength')
    positive(qp_MPa,True)
    positive(fck_MPa)
    out=dict(design_eligible=False, threshold_MPa=.45*fck_MPa,
             qp_review=qp_MPa>.45*fck_MPa, factor=None,
             status='missing_loading_history')
    if loading_MPa is not None:
        positive(loading_MPa,True)
    if fck_at_loading_MPa is not None:
        positive(fck_at_loading_MPa)
    if loading_MPa is None or fck_at_loading_MPa is None:
        return out
    ratio=loading_MPa/fck_at_loading_MPa
    if ratio>=1:
        return dict(out,status='check_strength_at_loading')
    return dict(out,ratio=ratio,status='conditional_multiplier',
                factor=exp(1.5*max(0.,ratio-.45)))
