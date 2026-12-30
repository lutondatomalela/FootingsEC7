"""Reproducible centred point-load benchmark. No peak filtering."""
from unittest.mock import patch
import json
import numpy as np
import pytest
import shapely
from footingsec7.r03c_mesh_peaks import mesh_peaks
from footingsec7.r03c_study import run_study

def test_series():
    p=json.loads('''{"project_name": "Synthetic R03C", "author": "LT", "foundation_registry": [{"kind": "isolated", "name": "P", "nodes": ["1"], "geometry": {"B": 2, "L": 2, "h": 0.6, "column_offset_x": 0, "column_offset_y": 0}}], "node_coordinates": {"1": {"x": 0, "y": 0}}, "action_reference_policy": "footing_top", "reaction_table": {"rows": [{"node": "1", "case": "a", "active": true, "FX": 0, "FY": 0, "FZ": 300, "MX": 0, "MY": 0, "MZ": 0}, {"node": "1", "case": "c", "active": true, "FX": 0, "FY": 0, "FZ": 200, "MX": 0, "MY": 0, "MZ": 0}, {"node": "1", "case": "q", "active": true, "FX": 0, "FY": 0, "FZ": 150, "MX": 0, "MY": 0, "MZ": 0}], "ec7_mode": "all_both", "fz_compression_sign": "positive", "invert_transverse_and_moments": true, "sls_cases": "c", "sls_frequent_cases": "", "sls_quasi_permanent_cases": "q"}, "geometry": {"gamma_concrete": 25, "gamma_backfill": 18, "D": 1}, "independent_mef_settings": {"kt_kN_m3": 10000, "mu": 0.5}}''')
    s=json.loads('''{"standalone_properties": {"Ecm_MPa": 33000, "nu": 0.2, "ks_kN_m3": 16000}, "mesh_sets": {"m": [{"names": ["P"], "step": 0.3, "single_divisions": 8}]}, "elu_selection": "a", "fill_thickness_cap_m": 0.6, "material": {"fcd": 20, "fyd": 434.7826086956522, "E": 33000, "Es": 200000, "fct": 2.9}, "fck": 30, "fyk": 500, "limits": {"sigma_c_C": 18, "sigma_c_QP": 13.5, "sigma_s_C": 400, "wk_QP": 0.4}, "ground_limits": {"pressure_CAR_kPa": 400, "pressure_ELU_kPa": 600, "settlement_QP_mm": 25}, "grade_above_top_m": 0.4, "design": {"P": {"uniform_catalogue": {"cover_mm": 50, "diameters": [16], "spacings": [125]}, "asw_by_direction": {"X": 0, "Y": 0}}}, "load_patches_wkt": {"P": ["POLYGON ((-0.2 -0.2,0.2 -0.2,0.2 0.2,-0.2 0.2,-0.2 -0.2))"]}}''')
    levels=(6,8,12,16,24)
    s['mesh_sets']={str(n):[dict(s['mesh_sets']['m'][0],single_divisions=n)] for n in levels}
    fixed={}
    def observe(analyses):
        for level,data in analyses.items():
            a=data['components'][0]['analysis']
            m=a['mesh']
            line=shapely.LineString([(.2,-1),(.2,1)])
            lengths=shapely.length(shapely.intersection(shapely.polygons(m.xy[m.faces]+m.origin),line))
            assert lengths.sum()==pytest.approx(2)
            for state,values in zip(a['variants'],a['stress']):
                if state['tag']=='C1 G_unf' and state['kind']=='ELU':
                    fixed[level]=abs(lengths@values[:,:,3].mean(axis=1))/2
        return mesh_peaks(analyses)
    with patch('footingsec7.r03c_mesh_peaks.mesh_peaks',side_effect=observe):
        result=run_study(p,s)
    rows=result['mesh_peaks']
    assert len(rows)==125 and not any(r['relaxed'] for r in rows)
    peaks={r['mesh']:abs(r['signed']) for r in rows if r['component']=='Mx' and r['variant']=='C1 G_unf'}
    for n in levels:
        print(n,peaks[str(n)],fixed[str(n)])
    assert peaks['24']>1.8*peaks['6']
    assert all(0<fixed[str(n)]<peaks[str(n)] for n in levels)
