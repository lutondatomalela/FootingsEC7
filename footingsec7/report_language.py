"""Presentation only. Technical identifiers and numerical values are not changed.
Machine-readable detailed worksheets retain their original field names.
"""
from collections.abc import Mapping
from dataclasses import asdict, is_dataclass
from math import isfinite
import re

LABELS={
 'case':'Combinação','caso':'Combinação','kind':'Tipo de combinação','name':'Designação',
 'member':'Fundação de origem','pad':'Fundação','element':'Elemento','physical_element':'Placa física','id':'Identificação do corte',
 'status':'Estado','reason':'Fundamentação','scope':'Âmbito','note':'Observação','field':'Grandeza',
 'length_m':'Comprimento (m)','width_m':'Largura (m)','area_m2':'Área (m²)','target_area_m2':'Área da faixa (m²)',
 'patch_cells':'Elementos do volume','coverage_target':'Cobertura da faixa','coverage_patch':'Cobertura do volume',
 'target_geometry_match':'Coincidência geométrica','geometry_hausdorff_m':'Distância de Hausdorff (m)',
 'interior_max_residual':'Residual interior máximo','max_relative_residual':'Residual relativo máximo',
 'head_negative_6d':'Resultantes da partição negativa (kN / kNm)','head_positive_6d':'Resultantes da partição positiva (kN / kNm)',
 'residual_6d':'Resíduos de forças e momentos (kN / kNm)','local_6d':'Resultantes locais (kN / kNm)',
 'width_requested_m':'Largura solicitada (m)','width_intersected_m':'Largura recuperada (m)','width_complete':'Largura completa',
 'nodal_action_reaction_residual':'Residual de ação–reação nodal','N_tension_kN':'Esforço normal, tração positiva (kN)',
 'M_bottom_kNm':'Momento, tração inferior positiva (kNm)','V_kN':'Esforço transverso (kN)',
 'M_min_kNm':'Momento resistente mínimo (kNm)','M_max_kNm':'Momento resistente máximo (kNm)',
 'As_top_mm2':'Área de aço superior (mm²)','As_bottom_mm2':'Área de aço inferior (mm²)',
 'axis':'Direção','face':'Face','side':'Lado','bar_index':'Número do varão','diameter_mm':'Diâmetro (mm)',
 'spacing_mm':'Espaçamento (mm)','phase_mm':'Deslocamento da grelha (mm)','transverse_axis_mm':'Coordenada transversal (mm)',
 'axis_long_z_mm':'Percurso do eixo do varão (mm)','individual':'Varão ajustado individualmente','setback_mm':'Recuo (mm)',
 'mandrel_mm':'Diâmetro do mandril (mm)','required_length_mm':'Comprimento necessário (mm)','available_path_mm':'Percurso disponível (mm)',
 'required_tail_mm':'Cauda necessária (mm)','available_tail_mm':'Cauda disponível (mm)','bar_A':'Varão A','bar_B':'Varão B',
 'clearance_lower_mm':'Folga mínima estimada (mm)','clearance_upper_mm':'Folga máxima estimada (mm)','required_clear_mm':'Folga necessária (mm)',
 'bars':'Varões','bent_ends':'Extremidades dobradas','clashes':'Interferências','uncertain':'Interferências por esclarecer',
 'requested':'Malha solicitada','used':'Malha utilizada','recovered':'Recuperação automática','attempts':'Tentativas',
 'raw_solved':'Variantes T3 resolvidas em bruto (sem dimensionamento)','total':'Total','accepted':'Aceites numericamente','blocked':'Bloqueadas','rejected':'Rejeitadas','without':'Sem resposta',
 'variant_identity_ok':'Identidade das variantes confirmada','expected':'Variantes previstas','evaluated':'Variantes avaliadas',
 'missing':'Em falta','duplicates':'Duplicadas','unexpected':'Inesperadas','complete':'Cobertura completa',
 'fck':'Resistência característica do betão à compressão, fck (MPa)','fyk':'Tensão de cedência característica do aço, fyk (MPa)',
 'alpha_cc':'Coeficiente αcc','gamma_c':'Coeficiente parcial do betão, γc','gamma_s':'Coeficiente parcial do aço, γs',
 'c_nom':'Recobrimento nominal (m)','crack_width_limit_mm':'Largura limite de fendas (mm)',
 'B':'Largura B (m)','L':'Comprimento L (m)','h':'Espessura h (m)','D':'Profundidade D (m)',
 'contact_method':'Formulação de contacto','increments':'Incrementos de carregamento','reference':'Referência',
 'required_area_m2':'Área necessária (m²)','declared_area_m2':'Área declarada (m²)','reference_MPa':'Tensão resistente de referência (MPa)',
 'force_kN':'Força (kN)','utilization':'Utilização','ratio':'Rácio','comparison':'Comparação',
 'steel_ratio':'Utilização do aço','compression':'Compressão','strut':'Biela','tie':'Tirante','node':'Nó',
 'boundary':'Fronteira','direction':'Direção','normal_global':'Normal no referencial global','origin_global':'Origem no referencial global',
 'x_m':'X (m)','y_m':'Y (m)','z_m':'Z (m)','method':'Método','count':'Número','components':'Componentes',
 'solver':'Motor de cálculo','software_version':'Versão do programa','reference_width_m':'Largura de referência (m)',
 'source':'Origem','side_negative':'Lado negativo','side_positive':'Lado positivo',
}
WORDS={'best':'melhor alternativa','max':'máximo','min':'mínimo','required':'necessário','available':'disponível',
       'provided':'adotado','effective':'efetivo','actual':'real','expected':'previsto','evaluated':'avaliado',
       'force':'força','forces':'forças','moment':'momento','moments':'momentos','residual':'residual','relative':'relativo',
       'area':'área','length':'comprimento','width':'largura','height':'altura','distance':'distância','depth':'profundidade',
       'concrete':'betão','steel':'aço','bar':'varão','bars':'varões','cover':'recobrimento','top':'superior','bottom':'inferior',
       'lower':'inferior','upper':'superior','face':'face','node':'nó','nodes':'nós','element':'elemento','elements':'elementos',
       'mesh':'malha','patch':'volume','target':'pretendido','geometry':'geometria','match':'coincidência','checks':'verificações',
       'variant':'variante','variants':'variantes','identity':'identidade','missing':'em falta','complete':'completo',
       'status':'estado','valid':'válido','ok':'satisfeito','signature':'assinatura','coverage':'cobertura','ratio':'rácio',
       'local':'local','global':'global','tension':'tração','compression':'compressão','strut':'biela','tie':'tirante',
       'anchor':'amarração','anchorage':'amarração','bend':'dobra','end':'extremidade','ends':'extremidades','count':'número',
       'positive':'positivo','negative':'negativo','reaction':'reação','actions':'ações','head':'secção','nodal':'nodal',
       'normal':'normal','tangential':'tangencial','discrete':'discreto','physical':'físico','accepted':'aceite',
       'method':'método','solver':'motor','reason':'motivo','reference':'referência','value':'valor','limit':'limite',
       'contact':'contacto','pressure':'pressão','shear':'esforço transverso','flexure':'flexão','spacing':'espaçamento',
       'section':'secção','case':'combinação','source':'origem','used':'utilizado','requested':'solicitado','validity':'validade',
       'balance':'equilíbrio','error':'erro','direction':'direção','convergence':'convergência','model':'modelo',
       'hash':'assinatura digital','sha256':'SHA-256','displacement':'deslocamento','settlement':'assentamento'}
UNITS={'kNm_m':'kNm/m','kN_m':'kN/m','mm2_per_m':'mm²/m','mm2':'mm²','m2':'m²','m3':'m³','kNm':'kNm','kN':'kN','MPa':'MPa','kPa':'kPa','mm':'mm','m':'m','deg':'°','pct':'%'}
VALUES={'gross':'Bruta','net':'Líquida','drained':'Drenada','undrained':'Não drenada','both':'Ambas','rectangular':'Retangular','circular':'Circular','isolated':'Sapata isolada','combined':'Sapata combinada','strip':'Sapata corrida','core':'Sapata de núcleo','ELS_QP':'ELS quase permanente','ELS_F':'ELS frequente','ELS_C':'ELS característica','ELS_FREQ':'ELS frequente','ELS_CHAR':'ELS característica','G_fav':'Ações permanentes favoráveis','G_unfav':'Ações permanentes desfavoráveis','G_A2':'Ações permanentes — conjunto A2','face':'Face do apoio','distance_d':'Distância d','positive':'Positivo','negative':'Negativo'}

def label(key):
    s=str(key)
    if s in LABELS:return LABELS[s]
    if '_' not in s:return s
    # Translate common components of new audit keys without altering symbols.
    unit=''
    for suffix in sorted(UNITS,key=len,reverse=True):
        if s.endswith('_'+suffix):s=s[:-len(suffix)-1];unit=' ('+UNITS[suffix]+')';break
    words=[WORDS.get(v,v) for v in s.split('_') if v]
    return ' '.join(words)[:1].upper()+' '.join(words)[1:]+unit

def value(v,*,field='',nested=False):
    if v is None:return '—'
    if isinstance(v,bool):return 'Sim' if v else 'Não'
    if isinstance(v,int):return str(v)
    if isinstance(v,float):
        if not isfinite(v):return 'Não finito' if v!=v else ('+∞' if v>0 else '−∞')
        if nested:return format(v,'.9g').replace('.',',')
        return (format(v,'.6g') if 0<abs(v)<.01 else f'{v:.3f}').replace('.',',')
    if is_dataclass(v):v=asdict(v)
    if hasattr(v,'tolist') and not isinstance(v,str):return value(v.tolist(),field=field,nested=nested)
    if isinstance(v,Mapping):
        return '\n'.join(f'{label(k)}: {value(x,field=str(k),nested=True)}' for k,x in v.items()) or 'Sem registos'
    if isinstance(v,(list,tuple)):
        if not v:return 'Sem registos'
        if '6d' in field.lower() and len(v)==6:
            return '\n'.join(f'{k}: {value(x,nested=True)}' for k,x in zip(('Fx','Fy','Fz','Mx','My','Mz'),v))
        if all(not isinstance(x,(list,tuple,Mapping)) for x in v):return ' · '.join(value(x,nested=True) for x in v)
        return '\n'.join(f'{i}. {value(x,nested=True)}' for i,x in enumerate(v,1))
    return VALUES.get(str(v),str(v))


def table_for_reading(headers, rows):
    """Preserve row order and values; only change presentation labels."""
    out=[]
    for row in rows:
        is_pair=headers==['Parâmetro','Valor'] or headers==['Campo','Valor']
        if is_pair and len(row)==2:
            out.append([label(row[0]),value(row[1],field=str(row[0]))]);continue
        if len(row)>len(headers):raise ValueError("Tabela de relatório: existem valores sem cabeçalho.")
        out.append([value(row[i] if i<len(row) else None,field=str(h)) for i,h in enumerate(headers)])
    return [label(x) for x in headers],out
