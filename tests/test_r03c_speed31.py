"""Regression against the original matrix reductions, independent of timing."""
from dataclasses import replace
import numpy as np
from footingsec7.r03c_section_resistance import (
    Material, _concrete_basis, _strip_basis, resistance,
)


def test_concrete_basis_keys_and_immutability():
    _concrete_basis.cache_clear()
    _strip_basis.cache_clear()
    try:
        args=(600.,(50.,550.),20.,435.,200000.)
        _strip_basis(*args)
        _strip_basis(600.,(65.,535.),20.,450.,210000.)
        assert _concrete_basis.cache_info().hits==1
        for array in _concrete_basis(600.,20.):
            assert not array.flags.writeable
        _strip_basis(650.,*args[1:])
        _strip_basis(600.,args[1],25.,*args[3:])
        assert _concrete_basis.cache_info().misses==3
    finally:
        _concrete_basis.cache_clear()
        _strip_basis.cache_clear()


def test_short_reduction_reproduces_matrix_curves_exactly():
    rng=np.random.default_rng(413)
    mat=Material(20.,435.,33000.,200000.,2.9)
    for count in range(1,6):
        for h in (400.,600.):
            grade=replace(mat,fcd=h/20)
            y=rng.uniform(40.,h-40.,count)
            areas=rng.uniform(100.,3900.,count)
            nc,mc,steel=_strip_basis(h,tuple(y),grade.fcd,grade.fyd,grade.Es)
            n=nc+(steel*areas).sum(1)/1000
            m=mc+(steel*areas*(y-h/2)).sum(1)/1e6
            comp=.002*grade.Es
            n=np.r_[grade.fyd*areas.sum()/1000,n,
                    -grade.fcd*(1000*h-areas.sum())/1000-comp*areas.sum()/1000]
            offset=np.sum(areas*(y-h/2))
            m=np.r_[grade.fyd*offset/1e6,m,-(comp-grade.fcd)*offset/1e6]
            order=np.argsort(n)
            actual=resistance(h,y,areas,grade)
            np.testing.assert_array_equal(actual[0],n[order])
            np.testing.assert_array_equal(actual[1],m[order])
