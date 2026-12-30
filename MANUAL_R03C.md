# FootingsEC7 v3.5.0 — Manual de utilização

[Primeiro cálculo](#primeiro-cálculo) · [Projeto](#cadastro-e-ações) · [Configuração](#configuração-pela-interface) · [Resultados](#resultados) · [Ajuda](#resolução-de-problemas)

## Instalação

Siga os passos de **README_R03C.txt**. O lançador Windows requer Python 3.12 x64. Mantenha a pasta completa. A primeira instalação requer acesso à Internet. Pode editar e guardar projetos antes de instalar o OpenSeesPy. Para executar o estudo integrado, instale o motor de acordo com os termos do titular.

## Primeiro cálculo

1. Abra **FootingsEC7.exe** e escolha **Ficheiro → Estudo integrado R03C**.
2. Em **Projeto JSON**, selecione `examples/synthetic-project.json`. Em **Configuração R03C JSON**, selecione `examples/synthetic-settings.json`.
3. Em **Nova pasta de resultados**, escolha a pasta principal e mantenha o nome da subpasta proposto pelo programa.
4. Deixe **Processos** em **JSON** e clique em **Calcular e exportar**.
5. Quando o cálculo terminar, abra **Síntese HTML**. Consulte a tabela **Fundações** e procure a sapata P.

O exemplo contém uma sapata de 2,00 × 2,00 m com 0,60 m de altura e uma reação vertical centrada. Os casos a, c e q aplicam 300, 200 e 150 kN, respetivamente. A configuração utiliza 8 divisões por lado.

|Grandeza|Caso|Máximo aproximado|Limite do exemplo|Utilização|
|---|---|---:|---:|---:|
|Pressão característica de serviço|c|72,517 kPa|400 kPa|18,1%|
|Pressão em estado limite último|a|105,445 kPa|600 kPa|17,6%|
|Assentamento quase permanente|q|3,746 mm|25 mm|15,0%|

Os máximos ficam abaixo dos três limites introduzidos. Esta comparação abrange apenas as grandezas indicadas. Os limites são dados do exemplo e não devem ser transferidos automaticamente para outra obra.

## Cadastro e ações

1. Importe as coordenadas e as reações. Confirme a correspondência entre nós, casos de carga e elementos físicos. Um nó de extremidade de parede pode pertencer à própria parede.
2. Reveja a convenção de sinais, a referência das ações e as unidades. Identifique as combinações de serviço e últimas. Na tabela de reações, selecione um nó e confira as seis componentes com o ficheiro de origem.
3. Defina as sapatas, paredes, vigas de equilíbrio, grupos monolíticos e propriedades do solo. Confira a planta antes de calcular.
4. Use **Guardar revisão…** para identificar o estado atual. **Histórico de revisões** permite recuperar uma revisão anterior. Guarde novamente se quiser mantê-la como revisão atual.
5. Abra **Ficheiro → Estudo integrado R03C**. Este percurso considera placas retangulares com topo comum, componentes independentes, ações pontuais ou lineares ao nível superior e interfaces físicas de vigas. Avalie separadamente as ações e geometrias que o modelo não admite.

|Parâmetro|Unidade|Interpretação|
|---|---|---|
|Coordenadas e dimensões em planta|m|Posição e extensão dos elementos no referencial global|
|Forças e momentos nodais|kN e kN·m|Componentes referidas aos eixos e à cota de aplicação adotados|
|Módulo de elasticidade do betão|MPa|Rigidez do material utilizada na análise|
|Coeficiente de Poisson e coeficiente de atrito|Adimensionais|Deformação transversal do material e limite de atrito da interface, respetivamente|
|Rigidez vertical e horizontal do terreno|kN/m³|Relação entre pressão e deslocamento no regime elástico do apoio|
|Pressão de contacto|kPa|Um kPa equivale a um kN/m²|
|Assentamento, recobrimento e diâmetros|mm|Deslocamento vertical ou dimensão da armadura indicada no campo|

## Configuração pela interface
Selecione o projeto e escolha **Criar / editar…**. Rever as propostas, incluindo os valores iniciais de E, coeficiente de Poisson, catálogo de varões e limites. Os campos não conhecidos devem ser preenchidos explicitamente pelo projetista. O módulo vertical, atrito e rigidez horizontal não se deduzem automaticamente de sigma_adm. A resistência ELU não é automaticamente multiplicada a partir da pressão admissível. Cota inicial da escavação medida acima do topo comum. Justifique o limite adotado para a espessura de aterro.
 
- Combinações: especificar ELU por IDs/intervalos, ELS-CAR e ELS-QP no projeto (ELS-FREQ opcional). Para C1/C2 distintos, usar explicit_da1 no cadastro, atribuir conjuntos disjuntos e declarar a referência de geração. No modo all_both os efeitos ELU são reutilizados. Não se demonstra DA1.
- Malha: definir passo de malha e divisões de placas independentes. Acrescentar níveis/refinamentos no editor estruturado quando necessário. Não pressupor convergência física de tensões locais.
- Áreas de carga: só propor após confirmar secções físicas no cadastro. Rever os polígonos, sobretudo paredes, auxiliares, pilares de bordo. Sem áreas de carga completas, a triagem longitudinal fica não avaliada.
- Armaduras das sapatas: catálogo simétrico de uma camada por direção e face, com espaçamento mínimo nominal 100 mm. Para camadas adicionais, usar candidatos completos no editor avançado. Definir as quatro faces e a profundidade dos eixos medida a partir da face. O menor As entre candidatos que satisfazem as triagens nas malhas fornecidas é selecionado. Não é uma otimização global. Sem solução, rever catálogo/solicitações. Não adotar armadura automaticamente.
- Editor avançado: abrir objetos e listas, editar valores numéricos/texto, adicionar/remover elementos. Permite conservar e editar configurações importadas, partições, sementes com referencial explícito, contornos de punçoamento e opções locais. As geometrias WKT estão em coordenadas globais de planta, em metros. O modelo não infere os contornos críticos a partir dos IDs dos nós.
- Guardar como novo ficheiro de configuração. Não substituir o projeto. Escolher uma nova pasta de resultados e Calcular e exportar.

## Triagem opcional das vigas de equilíbrio

1. Gere ou abra a configuração do estudo e escolha **Vigas…**. Selecione as vigas a analisar. Os valores introduzidos serão comuns à seleção.
2. Confirme o recobrimento nominal, o diâmetro do estribo, a dimensão máxima do agregado e o espaçamento entre eixos. O mínimo é 100 mm. Indique os diâmetros longitudinais separados por espaços. Inclua Ø32 apenas em casos excecionais.
3. Defina o máximo de disposições a verificar. Com 1, a análise detalha a primeira disposição que ultrapassa a triagem N–My e as reservas longitudinais. Um limite superior permite procurar alternativas. Atingir esse limite sem seleção deixa a verificação em aberto.
4. Para verificar N–My–Mz por amostragem, indique de 1 a 40 divisões. Em branco, o equilíbrio biaxial fica por avaliar. Aumentar as divisões e o número de tentativas pode prolongar o cálculo.
5. Se aplicável, permita o terceiro ramo interior para corte ou a segunda camada alinhada. O mínimo entre eixos também se aplica na vertical. A torção requer a cinta exterior fechada. Verifique a amarração, os cruzamentos e a execução.
6. Escolha **Aplicar às selecionadas**, reveja os parâmetros e guarde a configuração. **Desativar nas selecionadas** remove a triagem dessas vigas sem alterar a geometria.

Consulte na síntese HTML e no XLSX as tabelas de vigas disponíveis. Reveja os motivos de rejeição e os resultados das secções condicionantes. Uma disposição apresentada para diagnóstico não implica seleção. Os ELS das vigas utilizam N e My concomitantes. Ficam por avaliar o efeito de Mz em serviço, as flechas, a fluência e a retração. Na face com duas camadas, a estimativa de fendilhação considera apenas o aço exterior na taxa efetiva e despreza a contribuição do betão tracionado. A triagem não certifica o dimensionamento.

## Resultados

Abra **Consultar resultados...** para analisar as verificações por região. Use a memória PDF para consultar a planta e os mapas, a síntese HTML para localizar as verificações condicionantes e o Excel para filtrar as tabelas. O JSON permite reabrir os resultados.

A tabela Condicionantes em Excel e HTML e o quadro global em PDF identificam a combinação, a variante e a malha de cada máximo. A utilização corresponde ao quociente entre o máximo e o limite introduzido. Consulte as três linhas por fundação para distinguir a pressão em serviço, a pressão em ELU e o assentamento quase permanente. Cada mapa usa a escala da malha indicada. A cor mais intensa pode ocorrer abaixo do limite.


### Mapas e picos locais

Os mapas representam envolventes. Os máximos apresentados em dois pontos podem pertencer a combinações diferentes. Para verificar uma secção, consulte os esforços concomitantes da mesma variante, malha e posição.

Em **Picos locais**, identifique o grupo, o caso, a variante e a malha. A tabela preserva o sinal do valor de maior módulo. Mx, My e Mxy são momentos por unidade de largura (kN·m/m). Vx e Vy são esforços transversos por unidade de largura (kN/m). As coordenadas assinalam o centro do triângulo. O índice do ponto identifica onde foi recuperado o extremo.

Se o pico aumentar com o refinamento, reveja a área de introdução da carga, os apoios e as ligações. Compare os esforços na mesma secção física em várias malhas. A estabilização da pressão média não garante que o momento local tenha convergido. A tabela é um diagnóstico e não autoriza a eliminar o pico.

### Consulta por região

Em **Resultados → Verificações**, selecione a região. A primeira linha corresponde à maior utilização entre as verificações longitudinais disponíveis. Consulte o caso, a variante, a malha e a secção da mesma linha. O momento final inclui o acréscimo indicado na coluna ΔM. O desvio em micrómetros identifica o lado avaliado quando a secção coincide com uma aresta. Um travessão indica uma parcela indisponível ou não aplicável.

Antes de calcular, use **Comparar malhas** para consultar o registo sem alterar o projeto. A opção **JSON** mantém o número de processos definido na configuração. A seleção de 1 a 4 processos aplica-se à execução corrente. A utilização de vários processos pode exigir mais memória.

Após alterar o modelo ou a configuração, recalcule para uma pasta nova. Os ficheiros anteriores conservam os resultados da revisão em que foram gerados.

### Consulta de vigas nos resultados

No separador Vigas, selecione a viga para consultar os critérios de cada tentativa. O filtro de pendências inclui as vigas sem verificação biaxial e as que não foram configuradas. Uma célula de seleção vazia indica que não há disposição conjunta a apresentar. A tabela inferior conserva os diagnósticos da pesquisa automática. Os resultados de triagem exigem revisão pelo projetista.

## Resolução de problemas

|Situação|Procedimento|
|---|---|
|O editor abre, mas o estudo integrado não arranca|Execute `Diagnosticar_OpenSeesPy_Windows.bat` na pasta da instalação e confirme a disponibilidade do motor.|
|A importação indica uma coluna inválida|Confirme os identificadores Node e Case ou Node/Case, as seis componentes FX, FY, FZ, MX, MY e MZ e as respetivas unidades.|
|A armadura selecionada aparece em branco|Consulte as tentativas e os critérios por demonstrar. Distinga uma pesquisa esgotada de uma verificação incompleta.|
|O cálculo de contacto não converge|Reveja as unidades, os sinais, os apoios e o equilíbrio global. Consulte a mensagem do cálculo antes de alterar a malha. Descarte resultados parciais.|
|A pasta de resultados já existe|Escolha outra subpasta. O programa protege as exportações anteriores contra substituição.|

## Âmbito e limitações

A análise usa cascas ASDShellT3 e vigas de Timoshenko em regime elástico. O contacto é unilateral, com atrito elástico limitado pelo critério de Coulomb, sem histórico constitutivo. Os vãos livres das vigas não têm apoio do terreno.

As verificações incluem flexão composta, tensões e fendilhação nas secções avaliadas. O corte médio B e os diagnósticos de interfaces e punçoamento exigem revisão específica nas regiões de descontinuidade. Verifique separadamente as amarrações, sobreposições, arranques e compatibilidade das armaduras.

Cabe ao projetista confirmar as ações, as propriedades do terreno, os modelos e as verificações aplicáveis à obra, considerando a NP EN 1992-1-1 e a NP EN 1997-1 de primeira geração e os respetivos Anexos Nacionais aplicáveis.
