from dataclasses import replace

import numpy as np
import pytest

from footingsec7.r03c_section_resistance import Material, resistance, _strip_basis


def test_strip_cache_reuses_only_area_independent_terms():
    mat=Material(20,435,33000,200000,2.9)
    _strip_basis.cache_clear()
    try:
        initial=resistance(600,[60,530],[800,950],mat)
        changed=resistance(600,[60,530],[950,800],mat)
        assert _strip_basis.cache_info().hits==1
        assert not np.array_equal(initial[1],changed[1])
        changed[0][:]=0
        changed[1][:]=0
        replay=resistance(600,[60,530],[950,800],mat)
        for h,axes,grade in [(650,[60,530],mat),(600,[530,60],mat),
                             (600,[60,530],replace(mat,fcd=25)),
                             (600,[60,530],replace(mat,fyd=450)),
                             (600,[60,530],replace(mat,Es=190000))]:
            resistance(h,axes,[950,800],grade)
        assert _strip_basis.cache_info().misses==6
        with pytest.raises(ValueError):
            resistance(600,[60,530],[950,-1],mat)
        _strip_basis.cache_clear()
        cold=resistance(600,[60,530],[950,800],mat)
        np.testing.assert_array_equal(replay,cold)
    finally:
        _strip_basis.cache_clear()
