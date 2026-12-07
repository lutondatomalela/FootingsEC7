# Auditoria automática de convergência — 2.1.11-candidate

## Utilização

Em Resultados → Projeto completo, selecionar um elemento de um conjunto calculado e clicar em **Auditar convergência do conjunto**. Também disponível em Conjuntos · 3D → Auditorias e dados de detalhe. O cálculo utiliza uma cópia dos dados, com todas as combinações do conjunto, e desativa a recuperação automática de malha durante o estudo. A janela informa a fase, a variante/incremento e o tempo decorrido; permite cancelamento cooperativo. Exportar a auditoria em JSON ou TXT no mesmo menu. O programa não altera a malha do projeto.

Sequência nominal: 4×4, 8×6, 10×10, 12×12, 14×14, 16×16, 20×20, 24×24. As malhas geometricamente rejeitadas são registadas e não contam como refinamentos; o limite existente de 8 000 nós continua em vigor. A paragem antecipada exige duas transições consecutivas integralmente estáveis. Não se escolhe a malha com resultados resistentes mais favoráveis. Uma malha repetida fisicamente, mesmo com designação nominal diferente, invalida a transição. O controlo físico por placa inclui identificação das coordenadas/conectividade dos Q4, número, soma e maior área dos elementos; não prova por si só refinamento de todos os comprimentos locais ou convergência matemática.

## Critérios internos

Para duas grandezas assinadas comparáveis, |b−a| ≤ max(tolerância absoluta, tolerância relativa × max(|a|,|b|)). A área em contacto usa diferença absoluta de 0,01 (1 ponto percentual). Os limites relativos são 2% para pressão/deslocamento, 1% para resultantes, 5% para vigas/secções/punçoamento/armadura necessária. Os valores absolutos constam do JSON e são definidos em unidades físicas, incluindo 0,01 kN, 0,01 kN·m, 0,02 kPa, 0,005 mm, 0,000005 rad, 0,001 MPa, 0,001 para utilizações, 1 mm² e 1 mm²/m. Não são tolerâncias regulamentares nem uma licença para ignorar insuficiências resistentes. Os estados dos cálculos originais não são alterados.

São comparadas as ações com proveniência por origem e seis resultantes globais; pressões, contacto, deslocamentos de referência/máximos descendentes, diferenças e inclinações de referência; reações por placa, resultantes globais; seis esforços em ambos os extremos de cada viga, secções físicas com identificadores e coordenadas invariantes, e perímetros de punçoamento com base de armadura comparável. A envolvente de utilização é separada da comparação no mesmo perímetro; os contornos reforçados, quando disponíveis, exigem uma disposição física comparável. A área requerida à flexão My das vigas é calculada para a altura útil do candidato, no domínio de secção simplesmente armada; não confundir com área fornecida ou dimensionamento integral. As outras armaduras necessárias são comparadas somente quando calculadas. Resultados de pontos de Gauss (Mxx, Myy, Mxy, Vx, Vy) são picos de diagnóstico, não critério de aprovação de secções.

A exportação conserva todas as tentativas, os identificadores físicos, estados por combinação, totais por grupo e por caso, piores cinco comparações por grupo e até 100 causas de bloqueio por grupo/transição (com contagem integral), além dos picos de diagnóstico. Não grava cada comparação elementar para limitar volume. A falta de secções, a alteração de armadura/contorno, as falhas de convergência ou a cobertura incompleta impedem a conclusão. Os indicadores disponíveis continuam a ser apresentados mesmo quando outros grupos são incompletos. Uma auditoria da amostra não recomenda uma malha.

## Linha de comandos (opcional)

```sh
python tools/auditar_convergencia.py projeto.json auditoria.json --member S1
python tools/auditar_convergencia.py projeto.json ensaio.json --member S1 --cases 101 302 --meshes 8x6 10x10 12x12
```

Sem `--cases`, são utilizadas todas as combinações. `--cases` é uma amostra explicitamente identificada. O código de saída 1 significa que não há malha recomendada (inclui amostras e estudos incompletos); o relatório pode ter sido criado normalmente. O estudo é separado do cálculo de produção, para evitar multiplicar inesperadamente o tempo de cálculo. A estabilidade numérica não é a conformidade EC2/EC7. Os modelos de regiões D e as secções em malhas poligonais adaptativas ainda exigem recuperação/qualificação específica. Não são substituídos por picos pontuais.
