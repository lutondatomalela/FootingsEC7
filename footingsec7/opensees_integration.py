"""Comparação independente do modelo Winkler longitudinal com OpenSeesPy.

Em contacto integral usam-se as rigidezes de translação e rotação exatas
de cada base rígida. Em contacto parcial, molas verticais ENT distribuídas
respondem apenas à compressão. Deslocamentos positivos para baixo na saída.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import isfinite
from .opensees_runtime import OPENSEES_LOCK
from typing import Any

from .ssi import SSIResult, ssi_equivalent_nodal_loads


@dataclass(frozen=True)
class OpenSeesComparison:
    status: str
    detail: str
    executed: bool = False
    relative_error_max: float | None = None
    displacement_edge_mm: float | None = None
    displacement_inner_mm: float | None = None
    rotation_edge_mrad: float | None = None
    rotation_inner_mrad: float | None = None
    reaction_edge_kN: float | None = None
    reaction_inner_kN: float | None = None


def opensees_available() -> bool:
    """A importação é adiada: a aplicação funciona sem OpenSeesPy."""
    try:
        import openseespy.opensees  # noqa: F401
    except (ImportError, OSError):
        return False
    return True


def solve_linear_full_contact(**kwargs: Any) -> dict[str, float]:
    """Modelo independente de referência em contacto integral."""
    return _solve_contact(unilateral=False, **kwargs)


def _solve_contact(*, unilateral: bool, center_distance: float, beam_b: float,
                              beam_h: float, Ecm_MPa: float,
                              ks_edge: float, ks_inner: float,
                              B_edge: float, L_edge: float,
                              B_inner: float, L_inner: float,
                              N_edge: float, N_inner: float,
                              W_edge: float, W_inner: float,
                              M_edge: float, M_inner: float,
                              edge_column_offset: float,
                              beam_weight: float,
                              beam_weight_position: float) -> dict[str, float]:
    try:
        import openseespy.opensees as ops
    except (ImportError, OSError) as exc:
        raise RuntimeError('OpenSeesPy não está instalado. Instale a dependência '
                           'opcional através de Instalar_OpenSeesPy_opcional.bat.') from exc

    values = (center_distance,beam_b,beam_h,Ecm_MPa,ks_edge,ks_inner,
              B_edge,L_edge,B_inner,L_inner,N_edge,N_inner,W_edge,W_inner,
              M_edge,M_inner,edge_column_offset,beam_weight,beam_weight_position)
    if not all(isfinite(float(x)) for x in values):
        raise ValueError('OpenSeesPy: entradas não finitas.')
    if min(center_distance,beam_b,beam_h,Ecm_MPa,ks_edge,ks_inner,
           B_edge,L_edge,B_inner,L_inner) <= 0:
        raise ValueError('OpenSeesPy: rigidezes e dimensões devem ser positivas.')
    if not 0 <= beam_weight_position <= center_distance:
        raise ValueError('OpenSeesPy: posição da carga da viga fora do vão.')

    L = center_distance
    A = beam_b*beam_h
    E = Ecm_MPa*1000.  # MPa -> kN/m2
    I = beam_b*beam_h**3/12.
    V1, T1, V2, T2 = ssi_equivalent_nodal_loads(
        center_distance=L,N_edge=N_edge,N_inner=N_inner,
        W_edge=W_edge,W_inner=W_inner,M_edge=M_edge,M_inner=M_inner,
        edge_column_offset=edge_column_offset,beam_weight=beam_weight,
        beam_weight_position=beam_weight_position)
    Kv1 = ks_edge*B_edge*L_edge
    Kr1 = ks_edge*L_edge*B_edge**3/12.
    Kv2 = ks_inner*B_inner*L_inner
    Kr2 = ks_inner*L_inner*B_inner**3/12.

    with OPENSEES_LOCK:
        ops.wipe()
        try:
            ops.model('basic','-ndm',2,'-ndf',3)
            ops.node(1,0.,0.)
            ops.node(2,L,0.)
            ops.node(101,0.,0.)
            ops.node(102,L,0.)
            ops.fix(1,1,0,0)
            ops.fix(2,1,0,0)
            ops.fix(101,1,1,1)
            ops.fix(102,1,1,1)
            ops.geomTransf('Linear',1)
            ops.element('elasticBeamColumn',1,1,2,A,E,I,1)
            springs = []
            if unilateral:
                # Midpoint quadrature over each rigid footing. A rigid beam link
                # transfers both translation and rotation to each soil spring.
                strips = 128
                for center, x, width, depth, ks in (
                        (1, 0., B_edge, L_edge, ks_edge),
                        (2, L, B_inner, L_inner, ks_inner)):
                    for i in range(strips):
                        offset = width * ((i + .5) / strips - .5)
                        node = 1000 + (center - 1) * strips + i
                        ground = node + 1000
                        k = ks * depth * width / strips
                        ops.node(node, x + offset, 0.)
                        ops.node(ground, x + offset, 0.)
                        ops.fix(ground, 1, 1, 1)
                        ops.rigidLink('beam', center, node)
                        ops.uniaxialMaterial('ENT', node, k)
                        ops.element('zeroLength', node, ground, node,
                                    '-mat', node, '-dir', 2)
                        springs.append((center, ground, offset))
            else:
                for mat_tag, k in ((11,Kv1),(12,Kr1),(13,Kv2),(14,Kr2)):
                    ops.uniaxialMaterial('Elastic',mat_tag,k)
                ops.element('zeroLength',11,1,101,'-mat',11,12,'-dir',2,3)
                ops.element('zeroLength',12,2,102,'-mat',13,14,'-dir',2,3)
            ops.timeSeries('Linear',1)
            ops.pattern('Plain',1,1)
            # OpenSees Y+ para cima; referencial SSI w+ para baixo.
            ops.load(1,0.,-V1,-T1)
            ops.load(2,0.,-V2,-T2)
            ops.constraints('Transformation' if unilateral else 'Plain')
            ops.numberer('Plain')
            ops.system('BandGeneral')
            ops.test('NormUnbalance',1.e-8 if unilateral else 1.e-11,80)
            ops.algorithm('Newton' if unilateral else 'Linear')
            ops.integrator('LoadControl',1.)
            ops.analysis('Static')
            ok = ops.analyze(1)
            if ok != 0:
                raise ArithmeticError('OpenSeesPy: análise elástica não convergiu (código %s).' % ok)
            d1=ops.nodeDisp(1)
            d2=ops.nodeDisp(2)
            w1,t1=-float(d1[1]),-float(d1[2])
            w2,t2=-float(d2[1]),-float(d2[2])
            if not all(isfinite(x) for x in (w1,t1,w2,t2)):
                raise ArithmeticError('OpenSeesPy: deslocamentos não finitos.')
            qmin1=ks_edge*min(w1-t1*B_edge/2,w1+t1*B_edge/2)
            qmin2=ks_inner*min(w2-t2*B_inner/2,w2+t2*B_inner/2)
            reactions = [Kv1*w1, Kv2*w2]
            moments = [Kr1*t1, Kr2*t2]
            if unilateral:
                ops.reactions()
                reactions = [0., 0.]
                moments = [0., 0.]
                for center, ground, offset in springs:
                    force = float(ops.nodeReaction(ground, 2))
                    if not isfinite(force) or force < -1e-7:
                        raise ArithmeticError('Reação vertical incompatível com contacto unilateral.')
                    reactions[center-1] += force
                    moments[center-1] += offset*force
                target_m = T1 + T2 + L*V2
                residual_m = sum(moments) + L*reactions[1] - target_m
                tolerance = 1e-7 * max(1., abs(V1)+abs(V2))
                if abs(sum(reactions)-V1-V2) > tolerance or abs(residual_m) > tolerance*max(L,1.):
                    raise ArithmeticError('O modelo unilateral não fechou o equilíbrio global.')
                qmin1, qmin2 = max(0.,qmin1), max(0.,qmin2)
            return {
                'w_edge_mm':1000*w1,'w_inner_mm':1000*w2,
                'rotation_edge_mrad':1000*t1,'rotation_inner_mrad':1000*t2,
                'r_edge_kN':reactions[0],'r_inner_kN':reactions[1],
                'soil_m_edge_kNm':moments[0],'soil_m_inner_kNm':moments[1],
                'q_edge_min_kpa':qmin1,'q_inner_min_kpa':qmin2,
            }
        finally:
            ops.wipe()


def compare_with_opensees(analytical: SSIResult, **kwargs: Any) -> OpenSeesComparison:
    """Tenta validação cruzada; usa molas exclusivamente comprimidas quando há descolamento.

    ``executed`` só é verdadeiro se o resolvedor OpenSeesPy tiver sido
    realmente executado. Ausência de dependência nunca equivale a sucesso.
    """
    if not analytical.converged:
        return OpenSeesComparison('NÃO APLICÁVEL','Solução analítica não convergente.')
    if not opensees_available():
        return OpenSeesComparison('INDISPONÍVEL',
            'OpenSeesPy não encontrado neste Python; análise analítica mantida. '
            'Use o instalador opcional ou pip install openseespy.')
    try:
        values=(solve_linear_full_contact(**kwargs) if analytical.full_contact
                else _solve_contact(unilateral=True, **kwargs))
    except Exception as exc:
        return OpenSeesComparison('ERRO',f'OpenSeesPy não concluiu a análise: {exc}')
    keys=('w_edge_mm','w_inner_mm','rotation_edge_mrad','rotation_inner_mrad',
          'r_edge_kN','r_inner_kN','soil_m_edge_kNm','soil_m_inner_kNm')
    error=max(abs(values[key]-getattr(analytical,key))/max(1.,abs(getattr(analytical,key)))
              for key in keys)
    if min(values['q_edge_min_kpa'],values['q_inner_min_kpa']) < -1.e-6:
        return OpenSeesComparison('NÃO APLICÁVEL',
            'O modelo linear OpenSeesPy desenvolveu tração no terreno; não usar '
            'estes valores como contacto unilateral.',executed=True,relative_error_max=error)
    limit = 1.e-5 if analytical.full_contact else 1.e-3
    contact = "integral" if analytical.full_contact else "parcial (128 molas por sapata)"
    matched=error <= limit
    return OpenSeesComparison('COINCIDENTE' if matched else 'DIVERGÊNCIA',
        f'Comparação 2D em contacto {contact}: erro normalizado máximo {error:.3g} (limite {limit:g}) '
        'em assentamentos, rotações, reações e momentos do solo. '
        'Não constitui verificação de segurança EC7/EC2.',
        executed=True,relative_error_max=error,
        displacement_edge_mm=values['w_edge_mm'],displacement_inner_mm=values['w_inner_mm'],
        rotation_edge_mrad=values['rotation_edge_mrad'],
        rotation_inner_mrad=values['rotation_inner_mrad'],
        reaction_edge_kN=values['r_edge_kN'],reaction_inner_kN=values['r_inner_kN'])
