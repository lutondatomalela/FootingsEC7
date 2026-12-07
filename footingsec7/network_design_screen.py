"""Preliminary reinforcement candidates from accepted, redistributed MEF actions.
No design approval: membrane forces, local D-regions, punching, torsion, and
mesh-dependent concentration effects are not covered by this sizing screen.
"""
from dataclasses import replace
from .beam_span_actions import beam_action_points
from math import cos,sin,radians
from .network_rebar_search import choose_pair
from .beam_design import _flexural_face, _shear_design
from .calculation_progress import report


def design_screen(result,config,entries,project,*,anchor_profiles=None):
    anchor_profiles=anchor_profiles or {}
    mat=project.materials; byname={e['name']:e for e in entries}; out=[]
    accepted=[c for c in result.cases if c.status=='VERIFICAR' and c.pads]
    elu=[c for c in accepted if c.kind=='ELU']; qp=[c for c in accepted if c.kind=='ELS_QP']; els=[c for c in accepted if c.kind.startswith('ELS')]
    complete=len(accepted)==len(result.cases)
    def moment(e,angle):
        a,b,t=(e[k] for k in ('Mxx_kNm_m','Myy_kNm_m','Mxy_kNm_m'))
        u,v=cos(angle),sin(angle)
        mx=a*u*u+b*v*v+2*t*u*v;my=a*v*v+b*u*u-2*t*u*v
        mxy=(b-a)*u*v+t*(u*u-v*v)
        return abs(mx)+abs(mxy),abs(my)+abs(mxy)
    def maxima(cases,name,angle,direction):
        return max(((moment(e,angle)[direction],c.case,e['element']) for c in cases for e in c.plate_elements if e['pad']==name),default=None,key=lambda x:x[0])
    for index,pad in enumerate(config.get('members',[])):
        report('Armaduras das placas',index,len(config.get('members',[])),pad['name'])
        n=pad['name'];ang=radians(pad.get('angle_deg',0.));base=byname[n]
        cover=base.get('geometry',{}).get('c_nom',project.geometry.c_nom)
        geo=replace(project.geometry,B=pad['B'],L=pad['L'],h=pad['h'],c_nom=cover)
        inputs=[(maxima(elu,n,ang,i),maxima(qp,n,ang,i),maxima(els,n,ang,i)) for i in range(2)]
        pair=None; search_error=None
        if all(a for a,q,e in inputs):
            try:
                pair=choose_pair([(a[0],q[0] if q else 0.,e[0] if e else 0.) for a,q,e in inputs],geo,mat,anchorage=anchor_profiles.get(n,{}).get("rows"))
            except (ValueError,ArithmeticError,RuntimeError) as exc:search_error=str(exc)
        for i,direction in enumerate(('x','y')):
            a,q,e=inputs[i]
            row=dict(element=n,section=f'{direction} — ambas as faces (candidato)',status='POR VERIFICAR',complete=complete,source='Médias Gauss, |Mlocal|+|Mxy|; flexão simples, sem interação N-M; não é envolvente de secções físicas.')
            if not a:
                row['reason']='Sem recuperação ELU elegível (malha adaptativa, união ou casos rejeitados).';out.append(row);continue
            row.update(MEd=a[0],MEd_case=a[1],MEd_element=a[2])
            if pair is None:
                row['reason']=search_error or 'Sem par de armaduras geometricamente admissível no catálogo para flexão ELU.'
            else:
                r,diagnostics=pair[i]
                row.update(As_required=r.As_design_mm2_per_m,As_provided=r.As_provided_mm2_per_m,bars=f'Ø{r.diameter_mm:g}//{r.spacing_mm:g} mm',bar_diameter_mm=r.diameter_mm,bar_spacing_mm=r.spacing_mm,d_mm=r.d_mm,**diagnostics)
                notes=[]
                if 'anchorage_screen_utilization' in diagnostics:
                    notes.append('Amarração inferior reta integrada na procura; secções exteriores amostradas, regiões D e disposição real por verificar.')
                    row['anchorage_pending_sides']=anchor_profiles[n]['pending_sides']
                if q:row.update(wk_limit_mm=mat.crack_width_limit_mm,QP_case=q[1],QP_element=q[2],M_QP=q[0])
                else:
                    row.pop('wk_mm',None);notes.append('Sem combinação QP elegível; fendilhação pendente.')
                if e:row.update(ELS_case=e[1],ELS_element=e[2])
                else:notes.append('Sem combinações ELS elegíveis.')
                if diagnostics['screen_utilization']>1+1e-9:notes.append('Nenhum par satisfaz simultaneamente os critérios da procura (flexão, ELS e amarração quando disponível); candidato diagnóstico.')
                if diagnostics['cover_utilization']>1+1e-9:notes.append('Recobrimento inferior à exigência de durabilidade introduzida.')
                if not complete:notes.append('Envolvente incompleta.')
                if notes:row['reason']=' '.join(notes)
            out.append(row)
    for index,beam in enumerate(config.get('beams',[])):
        report('Armaduras das vigas',index,len(config.get('beams',[])),beam.get('name',''))
        n=beam.get('name');row=dict(element=n,section='Viga — ambos os lados',status='POR VERIFICAR',complete=complete,source='Secções extremas MEF no vão; flexão My e corte Vz separados. Sem interação N/Vy/Mz/T, sem regiões D, ancoragem ou ELS.')
        points=[(list(a),c.case,end) for c in elu for b in c.beam_actions if b.get('name')==n for a,end in beam_action_points(b)]
        if any(b.get('internal_rib') for c in elu for b in c.beam_actions if b.get('name')==n):
            row['reason']='Nervura incremental: esforços não representam a secção composta; candidato de viga isolada não aplicável.';out.append(row);continue
        if not points:row['reason']='Sem secções ELU aceites.';out.append(row);continue
        m=max(points,key=lambda x:abs(x[0][4]));v=max(points,key=lambda x:abs(x[0][2]));t=max(points,key=lambda x:abs(x[0][3]))
        row.update(MEd=abs(m[0][4]),MEd_case=m[1],MEd_end=m[2],MEd_concomitant=m[0],VEd=abs(v[0][2]),VEd_case=v[1],VEd_end=v[2],VEd_concomitant=v[0],TEd=abs(t[0][3]),TEd_case=t[1],TEd_end=t[2],TEd_concomitant=t[0])
        try:
            # Use the largest stirrup/longitudinal diameter supported by the catalogue.
            # This guarantees the conservative depth/fit even if Ø16 stirrups are chosen.
            cover=project.geometry.c_nom*1000;d=beam['h']*1000-cover-16-16
            f=_flexural_face('ambas',row['MEd'],mat,beam['b']*1000,d,cover,stirrup_dia_mm=16.)
            row.update(d_mm=d,beam_bar_diameter_mm=f.diameter_mm if f.feasible else None,MRd_kNm=f.m_rd_kNm,As_required=f.as_required_mm2,As_provided=f.as_provided_mm2,bars=f'{f.bars}Ø{f.diameter_mm}' if f.feasible else 'Sem candidato de camada única',reason=f.reason)
            if f.feasible:
                sh=_shear_design(row['VEd'],mat,beam['b']*1000,d,f.as_provided_mm2)
                row.update(stirrups=f'{sh.legs}Ø{sh.diameter_mm}//{sh.spacing_mm}' if sh.feasible else 'Sem candidato',shear_reason=sh.reason,VRdmax_kN=sh.vrdmax_kN,VRds_kN=sh.vrd_s_kN)
        except (ValueError,ArithmeticError,RuntimeError) as exc:row['reason']=str(exc)
        # Use the same candidate for all concomitant ELU ends and service envelopes.
        try:
            from .network_beam_search import choose_beam_candidate
            service=lambda group:[list(a) for c in group for b in c.beam_actions if b.get('name')==n for a,end in beam_action_points(b)]
            selected=choose_beam_candidate([a[0] for a in points],service(qp),service(els),beam['b'],beam['h'],project.geometry.c_nom,project.geometry,mat)
            if selected:
                for stale in ('As_required','shear_reason','VRdmax_kN','VRds_kN'):row.pop(stale,None)
                row.update(selected,source='Pesquisa de uma camada por face; flexão simples My, ELS e triagem Vy–Vz–T concomitante. Sem interação N–My–Mz, armadura longitudinal de torção, amarração ou regiões D.')
            else:row['reason']='Sem candidato conjunto de camada única para My/ELS e Vy–Vz–T; dados de flexão/corte separados apenas informativos. '+row.get('reason','')
        except (ValueError,ArithmeticError,RuntimeError) as exc:
            row['reason']+=' Pesquisa conjunta indisponível: '+str(exc)
        out.append(row)
    return out
