# Importação de reações — V2.0

**Reações nodais:** cabeçalho `Node/Case;FX (kN);FY (kN);FZ (kN);MX (kNm);MY (kNm);MZ (kNm)`; números em kN/kN·m. Quando a origem usa N ou N·m/N·mm, identifique a unidade no cabeçalho para que seja convertida. Sufixos nas células também são interpretados; células com unidades incompatíveis são recusadas.

**Reações lineares:** cabeçalho `Node/Case;FX (kN/m);FY (kN/m);FZ (kN/m);MX (kNm/m);MY (kNm/m);MZ (kNm/m)`; não utilizar kN/m² ou cargas nodais nesse formato. Cada ID corresponde a um troço físico de parede com comprimento e espessura confirmados.

**Importação por espaços:** quando não existem separadores de colunas inequívocos, só são permitidos dados já em kN/kN·m. Se for necessária conversão N → kN, exporte CSV ou XLSX, para identificar cada unidade sem ambiguidades.

Os componentes FX/FY/FZ são associados aos eixos e sinais indicados na importação, não interpretados automaticamente como cargas verticais favoráveis. Reveja o referencial dos momentos e a origem da excentricidade antes do cálculo.

A existência de momentos já considerados na análise de superestrutura pode originar dupla consideração de N·e se for introduzido outro braço sem confirmação do referencial.
