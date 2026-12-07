"""Frozen numerical reference for the 2026 validation campaign.
This pin applies to archived comparison tools, not to ordinary GUI analyses.
No code/version mismatch may be silently substituted for the reference.
"""
VERSION='2.1.27-candidate'
CODE_DIGEST='4f639faa58e23818720cfb7c3a1f5fc07140d0e02b9f11df933f194537ef43de'


def require_reference(version,code_digest):
    if (version,code_digest)!=(VERSION,CODE_DIGEST):
        raise ValueError('Motor numérico de referência incompatível: exige v2.1.27 e a assinatura de código original. Não recalcular com outro motor.')
