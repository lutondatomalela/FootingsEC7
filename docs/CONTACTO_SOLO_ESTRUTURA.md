# Estimativa de parâmetros de contacto tangencial

No editor da rede (ou da viga de equilíbrio legada), clique **Estimar μ e kt…**. Confirme o ângulo característico em estado crítico φ′cv,k, o tipo de interface, o coeficiente de Poisson **do solo** e a origem dos parâmetros. O valor inicial de φ′k vem do projeto apenas como sugestão; não demonstra φ′cv,k. O valor inicial ν=0,30 é uma hipótese editável. O ks é lido das sapatas no editor, não do betão ou de σadm.

## Atrito — condições drenadas, sem coesão

μk = tan δk; δk = rδ φ′cv,k. Para fundações betonadas no local pode adotar-se rδ=1, se a interface o justificar; para prefabricados de baixa rugosidade, rδ=2/3. Também se pode declarar uma razão própria (0 < rδ ≤ 1) com justificação. O enquadramento é NP EN 1997-1:2010, 6.5.3(10), referente ao ângulo de cálculo para resistência ao deslizamento; a calculadora usa o ângulo característico como hipótese de modelação. A verificação GEO de cálculo exige os fatores parciais adequados às combinações, independentemente do μk introduzido no modelo. Não introduzir μd automaticamente como μk.

## Rigidez tangencial — aproximação estática

Para base circular rígida à superfície de um semiespaço elástico homogéneo: Kv=4Gr/(1−ν), Kh=8Gr/(2−ν). Distribuindo ambas as rigidezes pela mesma área, estima-se kt/ks = Kh/Kv = 2(1−ν)/(2−ν). As unidades de ks e kt são kN/m³. G é o módulo de distorção e r o raio. Trata-se de uma transferência aproximada de rigidez global, não de uma determinação experimental da rigidez local da interface. Forma retangular, estratificação, embebimento, deformação da fundação, não linearidade e deslizamento podem alterar esta relação. Não é uma fórmula normativa do EC7.

Gazetas, G. (1991). *Formulas and Charts for Impedances of Surface and Embedded Foundations*. Journal of Geotechnical Engineering, 117(9), 1363–1381. DOI: [10.1061/(ASCE)0733-9410(1991)117:9(1363)](https://doi.org/10.1061/%28ASCE%290733-9410%281991%29117%3A9%281363%29).

Exemplo de estudo, não dados de projeto: φ′cv,k=30°, rδ=1, ν=0,30, ks=15 000 kN/m³ → μk=0,57735026919 e kt=12 352,9411765 kN/m³. No modelo nodal, Kt,i=kt×Ai (área tributária), pelo que se introduz kt sem multiplicar pela área.

## Aplicação e rastreabilidade

A janela calcula os resultados à medida que são preenchidos os campos. **Aplicar estimativa** exige a confirmação expressa das hipóteses e uma origem/justificação escrita. Os valores e a referência completa são transferidos para o editor e só persistem quando o conjunto é guardado. **Cancelar** não altera a configuração. A referência é identificada como preliminar e acompanha o modelo nos relatórios que já apresentam a fonte de contacto. Alterações posteriores a ks, μ ou kt que contradigam a estimativa registada são rejeitadas na edição e no cálculo; para dados medidos, introduza a nova justificação manual.

Na rede espacial atual, utilize a definição por fundação indicada abaixo; não se calcula uma média arbitrária. A análise permanece experimental até validação geotécnica e estrutural.

## Módulo de reação vertical ks (v2.0.7)

A estimativa pode ser aberta em Terreno, Planta de fundações ou no editor de vigas. Em Terreno/Planta selecione uma sapata ou viga física para aplicar ao conjunto; sem ligação ativa, a janela permite apenas um estudo informativo. A aplicação atualiza todas as ocorrências das sapatas selecionadas nas ligações físicas; resultados históricos tornam-se desatualizados.

| Método | Expressão | Hipóteses |
|---|---|---|
| Deformabilidade | ks = 1000 Es / [min(B,L)(1−ν²)Is] | Es em MPa, B,L em m; semiespaço elástico, Is indicado pelo projetista, adequado à geometria, rigidez e condições de assentamento |
| Assentamento independente | ks = 1000 Δq/Δw | Δq em kPa, Δw em mm, para a fundação e intervalo de pressão relevantes |
| Ensaio de placa | ks = 1000 Δq/Δw × fator de escala | A transposição da placa para a fundação é fundamentada e introduzida pelo projetista; não existe fator universal |
| Cenário de referência | ks = 1000 σadm/wlim | Hipótese de pré-dimensionamento; não caracteriza a rigidez real nem demonstra assentamentos |
| Manual | ks indicado | Fonte obrigatória |

Referência geral: NP EN 1997-1:2010 §6.6.2 e Anexo F (assentamentos). As fórmulas são relações de modelação e aproximações elásticas, não regras universais de dimensionamento do EC7. A rigidez nodal é ks × área tributária. ν = 0,30 e Is = 1,0 são apenas sugestões editáveis; Es não é presumido. O registo JSON contém método, entradas, dimensões, valor, fórmula e fonte; o relatório apresenta a fundamentação. Alterações à geometria ou ao valor estimado exigem nova estimativa ou indicação manual fundamentada. Para aplicar hipóteses comuns a várias fundações, confirme a representatividade em cada uma. Se ks variar, rever a referência de μ e kt; o motor admite valores individuais no modelo de rede atual.

## Contacto por fundação (2.0.8)

Cada fundação pode ter valores ks, μ e kt próprios. O modelo aplica as rigidezes por área tributária, sem média arbitrária. A saturação local é informativa se o equilíbrio e a lei constitutiva se mantiverem; o rácio EC7 global drenado é uma condição necessária e não prova isoladamente a segurança do conjunto. Ver FECHO_RELEASE.md.
