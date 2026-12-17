"""Compact review of evidence, not a normative approval or a second solve."""
from collections import Counter
from math import isfinite
from .soil_limit import is_sls_limit,is_uls_limit,is_analytical,is_estimated_elu,estimated_elu_note

HEADERS=['Área','Registos desfavoráveis','Registos pendentes','Comparações com limite satisfeito','Ação necessária']


def input_review(soil,cfg):
    """Explicit project inputs, not inferred DA1 or geotechnical provenance."""
    rows=[]
    mode=getattr(cfg,'ec7_mode','')
    reference=str(getattr(cfg,'da1_generation_reference','') or '').strip()
    if mode!='explicit_da1' or not reference:
        rows.append(['Ações DA1','PENDENTE','Confirmar listas C1/C2 e documento de geração A1/A2. Cenários ELU genéricos não demonstram DA1.'])
    else:
        rows.append(['Ações DA1','DECLARADO — CONFERIR','Conferir a referência documental e os fatores efetivamente aplicados nas ações importadas.'])
    if is_sls_limit(soil):
        if is_estimated_elu(soil):
            try: note=estimated_elu_note(soil)
            except ValueError as exc: note=str(exc)
            rows.append(['Capacidade GEO em ELU','HIPÓTESE — NÃO QUALIFICADA',note])
        else: rows.append(['Capacidade GEO em ELU','PENDENTE','σadm é critério ELS. Fornecer qRd documentado ou parâmetros geotécnicos para ELU.'])
        rows.append(['Pressão ELS','DECLARADO — CONFERIR' if str(soil.sigma_adm_source or '').strip() else 'PENDENTE','Confirmar origem de σadm e base bruta/líquida; estimativa não equivale a qRd documentado.'])
    elif is_uls_limit(soil):
        rows.append(['Capacidade GEO em ELU','DECLARADO — CONFERIR' if str(soil.q_rd_source or '').strip() and soil.q_rd_scope in ('both','C1','C2') else 'PENDENTE','Conferir fonte, âmbito DA1, área efetiva e inclinação.'])
        rows.append(['Pressão ELS','PENDENTE','qRd não define limite ELS. Definir critério de serviço independente, quando aplicável.'])
    elif is_analytical(soil):
        rows.append(['Capacidade GEO em ELU','DECLARADO — CONFERIR','Confirmar valores característicos e modelo drenado/não drenado, estratigrafia e água.'])
    else:
        rows.append(['Capacidade GEO em ELU','PENDENTE','Modo geotécnico não reconhecido.'])
    rows.append(['Movimentos e interação solo–estrutura','PENDENTE','Validar ks, kt, atrito, limites de movimento e assentamento diferido com estudo geotécnico.'])
    rows.append(['Estabilidade global, UPL e HYD','PENDENTE','Avaliar aplicação e verificar mecanismos não abrangidos pela análise Winkler.'])
    return rows


def _status(status,ratio=None):
    # Adverse stays adverse even if a partial record uses an unexpected label.
    if status in ('NÃO OK','CANDIDATO DESFAVORÁVEL','LIMITE NECESSÁRIO EXCEDIDO'):
        return 'bad'
    if status in ('OK','LIMITE SATISFEITO — VERIFICAR'):
        if isinstance(ratio,(int,float)) and not isinstance(ratio,bool) and isfinite(ratio) and ratio>=0:
            return 'bad' if ratio>1+1e-12 else 'limit'
    return 'pending'


def result_review(result, soil=None):
    """Counts by family and actual case/physical entity; no invented zero checks.
    Missing/rejected cases belong to coverage, not to favorable comparisons.
    For legacy result objects the soil-specific pressure expectation is unknown.
    """
    counters={name:Counter() for name in ('GEO — capacidade ELU','GEO — deslizamento/torção','ELS — pressão','ELS — movimentos','EC2 — candidatos')}
    from .variant_coverage import result_inventory
    if result_inventory(result)['invalid']:
        return [[family,None,None,None,'Cobertura inválida; recalcular antes de utilizar comparações.'] for family in counters]
    accepted=[c for c in result.cases if c.status=='VERIFICAR' and c.pads]
    for c in accepted:
        ha=c.horizontal_audit; names={p.name for p in c.pads}; geo=ha.get('geo_checks',[])
        if c.kind=='ELU':
            target=counters['GEO — capacidade ELU']; seen=set()
            for v in geo:
                if v.get('element') in names and str(v.get('check','')).startswith('Capacidade'):
                    target[_status(v.get('status'),v.get('ratio'))]+=1;seen.add(v['element'])
            target['pending']+=len(names-seen)
            s=ha.get('ec7_sliding_screen',{})
            counters['GEO — deslizamento/torção'][_status(s.get('status'))]+=1
        elif c.kind.startswith('ELS'):
            pressure=counters['ELS — pressão']; seen=set()
            for name,v in ha.get('els_pressure',{}).items():
                if name in names:pressure[_status(v.get('status'),v.get('ratio'))]+=1;seen.add(name)
            moves=counters['ELS — movimentos']; seen_move=set()
            for v in geo:
                title=str(v.get('check',''))
                if title.startswith('Pressão'):
                    if v.get('element') in names and v['element'] not in seen:
                        pressure[_status(v.get('status'),v.get('ratio'))]+=1;seen.add(v['element'])
                elif title.startswith(('Deslocamento','Diferença','Inclinação','Levantamento','Área mínima')):
                    moves[_status(v.get('status'),v.get('ratio'))]+=1
                    if title.startswith('Deslocamento') and v.get('element') in names:seen_move.add(v['element'])
            moves['pending']+=len(names-seen_move)
            # Missing records for an explicitly defined pressure criterion are visible.
            if soil is not None and (is_sls_limit(soil) or (is_analytical(soil) and soil.q_sls_limit>0)):
                pressure['pending']+=len(names-seen)
        for v in ha.get('ec2_candidate_checks',[]):
            counters['EC2 — candidatos'][_status(v.get('status'),v.get('ratio'))]+=1
    actions={
        'GEO — capacidade ELU':'Conferir DA1, qRd/parâmetros e contornos reais; uma estimativa de qRd não qualifica GEO.',
        'GEO — deslizamento/torção':'Triagem necessária; conferir interação, proveniência e mecanismos locais.',
        'ELS — pressão':'Confirmar base de pressão e fonte do limite; consultar combinações ELS.',
        'ELS — movimentos':'Deslocamentos Winkler; conferir assentamentos diferidos, rotações e limites.',
        'EC2 — candidatos':'Não adotados; verificar interação, convergência, amarração, regiões D e pormenorização.'}
    rows=[]
    for family,c in counters.items():
        n=sum(c.values());rows.append([family,c['bad'] if n else None,c['pending'] if n else None,c['limit'] if n else None,
            actions[family] if n else 'Sem registos nesta amostra. '+actions[family]])
    return rows


def attach_review(result,soil,cfg):
    inputs=input_review(soil,cfg)
    if result.mesh_audit.get('action_reference'):
        ar=result.mesh_audit['action_reference']
        if ar.get('reference_defined'):
            inputs.append(['Alturas e referencial das ações','HIPÓTESE ADOTADA','Ação no topo: z=h de cada sapata. Cotas inferidas; não são cotas de execução. Conferir convenção de momentos intrínsecos.'])
        else:inputs.append(['Alturas e referencial das ações','PENDENTE','Confirmar cotas reais de base, plano de redução e convenção dos momentos intrínsecos; as cotas inferidas não são cotas de execução.'])
    result.mesh_audit['review_overview']=dict(inputs=inputs,checks=result_review(result,soil),candidate_search=list(candidate_search_rows(result)),
        scope='Contagem de comparações existentes ou obrigatórias em casos aceites, não de verificações regulamentares concluídas. Ausência de registos não equivale a zero pendências.')


CANDIDATE_LABELS={
    'CANDIDATO_INDIVIDUAL':'Candidato individual — não adotado',
    'SEM_CANDIDATO_INDIVIDUAL':'Sem candidato individual demonstrado',
    'SEM_RESPOSTA':'Sem resposta ELU elegível',
    'SEM_CANDIDATO_COMUM':'Sem candidato comum',
    'ERRO_PESQUISA':'Pesquisa indisponível',
    'INAPLICAVEL':'Triagem não aplicável',
    'CANDIDATO_DESFAVORAVEL':'Candidato de triagem desfavorável',
    'CANDIDATO_TRIAGEM':'Candidato de triagem — não adotado',
}

def candidate_label(state):
    return CANDIDATE_LABELS.get(state,'Estado da pesquisa não demonstrado')

def candidate_search_rows(result):
    """One row per searched direction/beam, not a normative pass.
    Missing responses and no common candidate are distinct from a numerical
    comparison which exceeds a limit. Never count them as a satisfied limit.
    """
    for r in result.design_screen:
        state=r.get('candidate_search_state')
        if state is None:continue
        yield [r.get('element'),r.get('section'),candidate_label(state),
               'Completa' if r.get('complete') is True else 'Incompleta',
               r.get('MEd_case'),r.get('reason') or 'Comparação preliminar; armadura não adotada.']

CANDIDATE_HEADERS=['Elemento','Secção','Estado da pesquisa','Cobertura da amostra','Caso de flexão condicionante','Motivo / âmbito']
