"""Preliminary drained interface estimates; never a GEO resistance check."""
from dataclasses import dataclass
from math import isfinite, radians, tan, isclose

EC7 = 'NP EN 1997-1:2010, 6.5.3(10)'
GAZETAS = 'Gazetas (1991), DOI:10.1061/(ASCE)0733-9410(1991)117:9(1363)'
PREFIX = 'ESTIMATIVA PRELIMINAR (não validada geotecnicamente)'
INTERFACES = {
    'Betão moldado no local — δ = φcv': 1.0,
    'Prefabricado de baixa rugosidade — δ = 2/3 φcv': 2/3,
    'Relação δ/φcv definida pelo projetista': None,
}

def number(value, name):
    try:
        x = float(str(value).strip().replace(',', '.'))
    except (ValueError, TypeError):
        raise ValueError(f'{name}: introduza um número válido.') from None
    if not isfinite(x):
        raise ValueError(f'{name}: valor não finito.')
    return x

@dataclass(frozen=True)
class InterfaceEstimate:
    phi_cv: float
    ratio: float
    nu: float
    ks: float
    delta: float
    mu: float
    kt: float

    def reference(self, source, condition):
        source = str(source).strip()
        if not source:
            raise ValueError('Indique a origem dos parâmetros ou a hipótese de estudo.')
        return (f'{PREFIX}; {EC7}; {GAZETAS}; condições drenadas, sem coesão; '
                f'{condition}; phi_cv,k={self.phi_cv:.12g}°, delta/phi_cv={self.ratio:.12g}, '
                f'delta={self.delta:.12g}°, nu_solo={self.nu:.12g}, ks={self.ks:.12g} kN/m³; '
                f'mu_k={self.mu:.12g}, kt={self.kt:.12g} kN/m³; '
                'kt/ks=2(1-nu)/(2-nu), aproximação de rigidez estática para base circular rígida '
                'à superfície de semiespaço elástico homogéneo; distribuição pela mesma área; '
                'sem validação da resistência GEO/STR/ELS; origem/hipótese: '+source)


def estimate_interface(phi_cv, ratio, nu, ks):
    phi, ratio, nu, ks = (number(v, n) for v,n in zip(
        (phi_cv,ratio,nu,ks),('φcv,k','δ/φcv','ν do solo','ks')))
    if not 0 < phi < 90: raise ValueError('φcv,k deve estar entre 0° e 90° (exclusive).')
    if not 0 < ratio <= 1: raise ValueError('δ/φcv deve ser > 0 e ≤ 1.')
    if not 0 <= nu < .5: raise ValueError('ν do solo deve ser ≥ 0 e < 0,50 (hipótese drenada).')
    if ks <= 0: raise ValueError('ks deve ser positivo.')
    delta=phi*ratio; mu=tan(radians(delta)); kt=ks*(2*(1-nu)/(2-nu))
    if not (0 < mu <= 2 and isfinite(kt) and kt > 0):
        raise ValueError('Resultado fora do domínio admitido pelo motor (0 < μ ≤ 2; kt > 0).')
    return InterfaceEstimate(phi,ratio,nu,ks,delta,mu,kt)


def common_network_ks(text):
    """Use the editor's live member rows, never a stale project default."""
    values=[]
    for line in text.splitlines():
        if not line.strip(): continue
        parts=line.split(';')
        if len(parts) < 7: raise ValueError('Complete a tabela de fundações, incluindo ks.')
        k=number(parts[6],f'ks de {parts[0].strip()}')
        if k <= 0: raise ValueError('Todos os ks devem ser positivos.')
        values.append(k)
    return uniform_ks(values)


def uniform_ks(values):
    values=[number(v,'ks') for v in values]
    if len(values)<2: raise ValueError('Introduza pelo menos duas fundações na rede.')
    if any(v<=0 for v in values): raise ValueError('Todos os ks devem ser positivos.')
    if any(not isclose(k,values[0],rel_tol=1e-12,abs_tol=1e-9) for k in values):
        raise ValueError('Os ks da rede são diferentes. O motor admite apenas um kt comum; '
                         'defina-o manualmente com justificação geotécnica. Não se calcula uma média automática.')
    return values[0]


def check_estimated_reference(reference, mu, kt, ks):
    """Refuse stale generated values after a change to ks, mu or kt."""
    if not reference.startswith(PREFIX): return
    import re
    # The generated text is persisted by the existing JSON schema.
    for key, actual in [('ks',ks),('mu_k',mu),('kt',kt)]:
        match=re.search(r'(?:^|[;,] )'+key+r'=([0-9.eE+\-]+)',reference)
        if not match or not isclose(float(match[1]),actual,rel_tol=1e-9,abs_tol=1e-9):
            raise ValueError('Parâmetros diferentes da estimativa registada. Recalcule μ e kt ou '
                             'substitua a referência por uma justificação manual explícita.')


def check_strap_estimated_reference(model):
    reference=model.contact_source
    if not reference.startswith('Bordo: '+PREFIX): return
    refs=reference.split(' || ',1)
    if len(refs)!=2 or not refs[1].startswith('Interior: '+PREFIX):
        raise ValueError('Referência da estimativa incompleta; recalcule os parâmetros.')
    for key,ref in zip(('edge','inner'),refs):
        check_estimated_reference(ref.split(': ',1)[1],getattr(model,f'mu_{key}'),
            getattr(model,f'kt_{key}_kN_m3'),getattr(model,f'ks_{key}_kN_m3'))


def contact_settings(values):
    """Store individual estimates without averaging ks. Uniform legacy format retained."""
    if not values:raise ValueError('Sem estimativas de contacto.')
    records={n:dict(mu=v.mu,kt_kN_m3=v.kt,reference=ref) for n,(v,ref) in values.items()}
    first=next(iter(records.values()))
    if all(v==first for v in records.values()):return dict(first)
    return dict(mu=first['mu'],kt_kN_m3=first['kt_kN_m3'],reference='Parâmetros por sapata — consultar estimativas individuais.',by_pad=records)
