"""Bounded EC2 §§6.5/8.4 review: all nominal beam ends, no invented STM.

Straight continuation geometry on independent rectangular footings, with a
known rectangular or circular column face. Check actual common candidate bars
when available. Full-yield bond with eta1=.7, alpha_i=1 is a sufficient length
screen, not proof of actual anchorage or of the D-region strength. Bent bars,
relative beam/footing levels, column starter clashes and complex load paths are
outside the simple domain. Always retain an explicit non-approved state.
"""
from collections import defaultdict
from math import isfinite
from .peak_joint_evidence import physical_beam_specs
from .joint_port_geometry import isolated_joint,screen_port
from .network_beam_anchorage import screen_end
from .data import LONGITUDINAL_BAR_DIAMETERS_MM

HEADERS=('Viga','Extremo','Fundação nominal','Variantes ELU com terminal','Ø candidato (mm)',
         'Comprimento reto mínimo disponível (mm)','lbd a fyd (mm)','Estado','Motivo')
FIELDS=('beam','side','member','elu_terminal_count','candidate_phi_mm','available_mm','required_mm','status','reason')

def attach_simple_joint_scope(result,config,entries,materials,beam_cover_m):
    out=[];result.mesh_audit['simple_joint_scope']=out
    byname={e['name']:e for e in entries};members={m['name']:m for m in config.get('members',[])}
    candidates=defaultdict(list)
    for r in result.design_screen:
        if r.get('section','').startswith('Viga'):candidates[r['element']].append(r)
    elu=[c for c in result.cases if c.kind=='ELU'];accepted=[c for c in elu if c.status=='VERIFICAR']
    try:specs=physical_beam_specs(config,result.union_audit)
    except (ValueError,TypeError,KeyError):specs={}
    # Index actual beam endpoints per accepted case without evaluating geometry per case.
    raw=defaultdict(list)
    for c in accepted:
        for b in c.beam_actions:raw[b['name']].append((c.case,b))
    merged={n for u in result.union_audit for n in u.get('members',[])}
    for nominal in config.get('beams',[]):
        name=nominal['name'];spec=specs.get(name)
        for side,key,opp in [('A','start','B'),('B','end','A')]:
            member=nominal[key];rec=dict(beam=name,side=side,member=member,elu_terminal_count=0,
                status='FORA DO ÂMBITO SIMPLES',design_eligible=False,reference='NP EN 1992-1-1 §§6.5, 8.4',
                reason='Modelo resistente da região D e compatibilidade da gaiola não demonstrados.')
            out.append(rec)
            if byname.get(member,{}).get('kind')!='isolated' or member in merged:
                rec['reason']='Fundação combinada/corrida/núcleo ou união: face de referência e caminho resistente específicos; verificação local externa.';continue
            try:
                if spec is None:raise ValueError('Identidade dos proprietários físicos não validada.')
                data=[]
                for case,b in raw[name]:
                    if (b.get('start'),b.get('end'))!=(spec['start'],spec['end']) or b.get('internal_rib'):continue
                    w=b.get('global_force_'+side,[]);a=b.get('global_'+side,[]);z=b.get('global_'+opp,[])
                    if len(w)!=6 or len(a)!=2 or len(z)!=2 or not all(isfinite(float(v)) for v in (*w,*a,*z)):continue
                    if spec.get('start_node' if side=='A' else 'end_node') and str(b.get('node_'+side))!=str(spec['start_node' if side=='A' else 'end_node']):continue
                    data.append((case,tuple(a),tuple(z)))
                rec['elu_terminal_count']=len(data)
                if not data or len({d[0] for d in data})!=len(data) or len({d[1:] for d in data})!=1:raise ValueError('Geometria/identidade do terminal não unívoca.')
                _,point,other=data[0];axis=(other[0]-point[0],other[1]-point[1]);g=byname[member]['geometry'];m=members[member]
                base,face,radius=isolated_joint(m,g,point,allow_circular=True)
                upper=screen_port(base,face,point,axis,float(spec['b']),float(spec['h']),float(m['h']),float(g['c_nom']),beam_cover_m,LONGITUDINAL_BAR_DIAMETERS_MM,face_radius_m=radius)
                rec['catalogue_geometry']=upper
                if upper['all_below_basic_minimum']:
                    rec.update(status='SOLUÇÃO RETA INSUFICIENTE',reason='Nenhum diâmetro do catálogo atinge o mínimo geométrico de amarração para além da face projetada. Solução alternativa e região D fora do âmbito simples.')
                else:
                    rec.update(status='POR VERIFICAR',reason='Limite geométrico do catálogo não exclui solução reta; armadura comum e região D por verificar.')
                cs=candidates[name]
                if len(cs)!=1 or not cs[0].get('beam_bar_diameter_mm') or not cs[0].get('beam_stirrup_diameter_mm'):continue
                # Axis of screen_end is always A -> B. screen_port above uses the direction into the span.
                a_to_b=axis if side=='A' else (-axis[0],-axis[1])
                detail=screen_end(base,point,a_to_b,side,spec,cs[0],materials,beam_cover_m=beam_cover_m,pad_cover_m=float(g['c_nom']),pad_h_m=float(m['h']),support_face=face,support_radius_m=radius)
                rec.update(candidate_phi_mm=detail['bar_diameter_mm'],available_mm=detail['minimum_beyond_face_mm'],required_mm=detail['required_full_yield_mm'],candidate_straight=detail,candidate_complete=bool(cs[0].get('complete')))
                if rec['status']=='SOLUÇÃO RETA INSUFICIENTE':continue
                if detail['minimum_beyond_face_mm'] is not None and detail['minimum_beyond_face_mm']+1e-6<max(100.,10*detail['bar_diameter_mm']):
                    rec.update(status='SOLUÇÃO RETA INSUFICIENTE',reason='Pelo menos um varão candidato não atinge o mínimo geométrico da solução reta.')
                elif detail['passed']:
                    rec.update(status='COMPRIMENTO RETO SATISFEITO — POR VERIFICAR',reason='Comparação a fyd no plano médio nominal; cotas, arranques, aderência efetiva e região D por verificar.')
                else:
                    rec.update(status='POR VERIFICAR',reason='Comprimento insuficiente para a hipótese conservadora a fyd; tensão efetiva e solução alternativa por verificar.')
            except (ValueError,TypeError,KeyError,ArithmeticError,RuntimeError) as exc:
                rec['reason']=str(exc)+'; sem aprovação de amarração ou região D.'
    return out

def rows(result):
    for r in result.mesh_audit.get('simple_joint_scope',[]):yield [r.get(k) for k in FIELDS]
