"""Camada editorial para relatórios HTML de conjuntos; sem alterar resultados.

O relatório mantém todos os cálculos originais mas apresenta uma síntese,
âncoras por capítulo e apêndices recolhidos para navegação mais clara.
"""
from __future__ import annotations
import html
import re
from collections import Counter
from .results_unified import summarize, exceptional_settlements

CSS = r'''
<style id="footings-professional">
:root{--ink:#182d3e;--muted:#556c7e;--navy:#173d58;--line:#dbe4eb;--surface:#f5f8fa}
body{font:13px 'Courier New',monospace;max-width:1320px;margin:auto;padding:32px;background:#fff;color:var(--ink);line-height:1.5}
h1{font-size:24px;margin:8px 0}h2{font-size:16px;border-bottom:1px solid var(--line);padding-bottom:8px;margin-top:30px}
h3{font-size:14px}p{max-width:120ch}.report-summary{border:1px solid var(--line);border-radius:8px;background:var(--surface);padding:18px;margin:20px 0}
.report-meta{display:flex;gap:12px;flex-wrap:wrap;color:var(--muted)}.report-pill{display:inline-block;border-radius:4px;padding:4px 9px;background:#ebf0f4}
.report-metrics{display:grid;grid-template-columns:repeat(auto-fit,minmax(165px,1fr));gap:9px;margin:15px 0}
.report-metric{background:#fff;border:1px solid var(--line);border-radius:6px;padding:12px}
.report-metric strong{display:block;font-size:20px;color:var(--navy)}.report-metric span{font:12px 'Courier New',Courier,monospace;color:var(--muted)}
.report-warning{background:#fff6ed;border-left:3px solid #bd6a35;padding:11px 15px;margin:12px 0}
.report-nav{display:flex;flex-wrap:wrap;gap:7px;margin:15px 0}.report-nav a{color:var(--navy);border:1px solid var(--line);padding:5px 8px;border-radius:4px;text-decoration:none;font-size:12px}
.report-nav a:hover{background:#e8f1f7}.table-scroll{max-width:100%;overflow-x:auto;border-radius:5px;margin:10px 0 22px}
table{border-collapse:collapse;width:100%;margin:0;min-width:650px}td,th{border:1px solid #d3dee7;padding:7px;vertical-align:top}
th{background:#eaf1f6;white-space:nowrap}tr:nth-child(even) td{background:#f8fafc}.report-annex{border:1px solid var(--line);border-radius:6px;padding:11px;margin:15px 0}
.report-annex summary{font-weight:bold;color:var(--navy);cursor:pointer;font-size:14px}.report-annex .table-scroll{margin-top:10px}
@media print{body{padding:0;font-size:10px}.report-nav{display:none}.report-annex{break-inside:auto}.report-metrics{grid-template-columns:repeat(4,1fr)}.table-scroll{overflow:visible}table{min-width:0}th{white-space:normal}}
</style>
'''


def professionally_format_strap_report(document: str, result) -> str:
    overview=summarize(result, 'strap')
    esc=html.escape
    unique=Counter((row.group,row.check,row.status) for row in overview.checks if row.status in ('VERIFICAR','NÃO OK'))
    preview=list(sorted(unique.items(),key=lambda it:(it[0][2]!='NÃO OK',-it[1],it[0][0])))[:9]
    abnormal=exceptional_settlements(result)
    mef=sum(1 for c in result.cases if c.opensees_3d and c.opensees_3d.executed)
    summary='''<section class="report-summary" aria-label="Síntese executiva">
    <h2 id="sintese-executiva">Síntese executiva — conjunto completo</h2>'''
    summary+=('<div class="report-meta"><span class="report-pill">Conjunto: '+esc(overview.name)+'</span>'
              '<span class="report-pill">' + esc(overview.method) + '</span></div>')
    items=(('Estado global',overview.status),('Combinações',str(overview.combinations)),
           ('Não conformidades',str(overview.failed)),('Verificações pendentes',str(overview.pending)),
           ('MEF 3D executadas',str(mef)))
    summary+='<div class="report-metrics">'+''.join('<div class="report-metric"><span>'+esc(label)+'</span><strong>'+esc(value)+'</strong></div>' for label,value in items)+'</div>'
    summary+='<p>Os esforços e as propostas preliminares não equivalem a verificações EC2/EC7 concluídas. '
    summary+='Resultados do modelo 1D e do MEF 3D nunca devem ser confundidos.</p>'
    if abnormal:
        summary+='<div class="report-warning"><b>Controlo de plausibilidade — assentamentos</b>: '
        summary+=esc(f'{len(abnormal)} combinações têm assentamentos superiores à espessura da sapata; ') 
        summary+='rever imediatamente a rigidez e as unidades do solo. A primeira ocorrência é '+esc(abnormal[0])+'</div>'
    if preview:
        summary+='<h3>Verificações condicionantes (agrupadas, sem repetição por combinação)</h3>'
        summary+='<div class="table-scroll"><table><thead><tr><th>Grupo</th><th>Verificação</th><th>Estado</th><th>Ocorrências</th></tr></thead><tbody>'
        summary+=''.join('<tr><td>'+esc(group)+'</td><td>'+esc(name)+'</td><td>'+esc(st)+'</td><td>'+str(count)+'</td></tr>' for (group,name,st),count in preview)
        summary+='</tbody></table></div>'
    summary+='</section>'
    # IDs estáveis para navegação; etiquetas não dependem dos identificadores de casos.
    titles=['Orientação geométrica adotada','Ações espaciais NÃO verificadas',
            'Passaporte vetorial das ações','Equilíbrio e envolventes',
            'Pré-dimensionamento estrutural EC2 da viga','Interação solo–viga–sapatas',
            'Pré-dimensionamento EC2 a partir dos esforços MEF 3D',
            'Sapatas — proposta bidirecional EC2 baseada em ShellMITC4','Verificações','Bibliografia']
    paths=[]
    for i,title in enumerate(titles):
        pat=r'(<h2>)([^<]*'+re.escape(title)+r'[^<]*)(</h2>)'
        def repl(m, i=i):
            paths.append((f'capitulo-{i}',re.sub(r'\s+',' ',m.group(2)).strip()))
            return '<h2 id="capitulo-'+str(i)+'">'+m.group(2)+'</h2>'
        document=re.sub(pat,repl,document,count=1,flags=re.I)
    nav='<nav class="report-nav" aria-label="Índice do relatório"><a href="#sintese-executiva">Síntese</a>'
    nav+=''.join('<a href="#'+ident+'">'+esc(title)+'</a>' for ident,title in paths)+'</nav>'
    document=document.replace('</head>',CSS+'</head>',1)
    # Acrescentar sumário imediatamente após o cabeçalho da primeira página.
    first_end=document.find('</p>',document.find('<h1>'))
    if first_end>=0:
        document=document[:first_end+4]+summary+nav+document[first_end+4:]
    # Recolher os dois apêndices mais extensos por defeito; TODOS os dados continuam disponíveis.
    for i in (2,8):
        pattern=r'(<h2 id="capitulo-'+str(i)+r'">.*?</h2>)(.*?)(?=<h2(?: id=|>)|</body>)'
        def fold(m,i=i):
            return '<details class="report-annex"><summary>'+re.sub('<[^>]*>','',m.group(1))+' — abrir detalhe</summary>'+m.group(2)+'</details>'
        document=re.sub(pattern,fold,document,count=1,flags=re.S)
    document=re.sub(r'(<table>.*?</table>)',r'<div class="table-scroll">\1</div>',document,flags=re.S)
    return document


def professionally_format_standard_report(document: str, result, typology: str) -> str:
    """Aplica a mesma identidade visual e a mesma síntese às outras tipologias."""
    overview=summarize(result,typology)
    esc=html.escape
    metrics=(('Estado',overview.status),('Combinações',str(overview.combinations)),
             ('Não conformidades',str(overview.failed)),('Por verificar',str(overview.pending)))
    panel='<section class="report-summary" id="sintese-executiva"><h2>Síntese executiva — '+esc(overview.typology)+'</h2>'
    panel+='<div class="report-meta"><span class="report-pill">'+esc(overview.name)+'</span>'
    panel+='<span class="report-pill">'+esc(overview.method)+'</span></div>'
    panel+='<div class="report-metrics">'+''.join('<div class="report-metric"><span>'+esc(k)+'</span><strong>'+esc(v)+'</strong></div>' for k,v in metrics)+'</div>'
    panel+='<p>Os resultados devem ser interpretados no domínio de validade do modelo. Verificações pendentes não podem ser consideradas aprovadas.</p></section>'
    if '</head>' in document:
        document=document.replace('</head>',CSS+'</head>',1)
    else:
        document=document.replace('<h1>',CSS+'<h1>',1)
    # Após o título principal para manter o cabeçalho editorial original.
    idx=document.find('</h1>')
    if idx>=0:
        document=document[:idx+5]+panel+document[idx+5:]
    # Colocar o detalhe atrás de um bloco expansível evita dezenas de páginas
    # de tabela no primeiro acesso, mas conserva 100% da rastreabilidade.
    title='Verificações regulamentares' if typology=='isolated' else 'Síntese de verificações'
    marker='<h2>'+title+'</h2>'
    if len(overview.checks)>35 and marker in document:
        start=document.index(marker)
        end=document.find('</table>',start)
        if end>=0:
            end+=len('</table>')
            raw=document[start+len(marker):end]
            document=document[:start]+'<details class="report-annex"><summary>'+esc(title)+' — '+str(len(overview.checks))+' registos (abrir)</summary>'+raw+'</details>'+document[end:]
    document=re.sub(r'(<table>.*?</table>)',r'<div class="table-scroll">\1</div>',document,flags=re.S)
    return document
