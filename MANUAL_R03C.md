# FootingsEC7 — Manual de utilização

**Versão 3.1.0 | Análise e dimensionamento de fundações superficiais**

Este manual descreve a preparação do modelo, a configuração do cálculo e a interpretação dos resultados.

**Percurso de utilização:** Projeto → Configuração → Cálculo → Resultados → Verificação.

## 1. Instalação

1. Descarregar a [versão oficial](https://github.com/lutondatomalela/FootingsEC7/releases/latest) e extrair o ZIP integralmente.
2. Instalar Python 3.12 x64 e Microsoft Visual C++ Redistributable x64.
3. Executar `Instalar_FootingsEC7_Windows.bat` e `Instalar_OpenSeesPy_Windows.bat`.
4. Abrir `FootingsEC7.exe`.

A primeira instalação requer acesso à Internet. Manter o executável na pasta da aplicação. Consultar as [instruções de instalação](README_R03C.txt) para informação complementar.

## 2. Preparação do projeto
Abrir FootingsEC7.exe e utilizar o editor de projeto existente. Importar coordenadas/reacções, definir sapatas, paredes, vigas de equilíbrio, grupos monolíticos, geometrias e parâmetros de solo. Guardar o projeto. Selecionar Ficheiro > Estudo integrado R03C. O modo R03C aceita a geometria de topo comum e placas retangulares, componentes independentes, ações pontuais/lineares a nível superior e interfaces físicas de vigas. Uma geometria ou ação não suportada deve ser corrigida ou avaliada fora deste percurso, não ignorada. Não inferir um pilar independente de um nó de extremidade de parede.

## 3. Configuração do cálculo
Selecionar o projeto, Criar / editar..., preencher o formulário. Rever as propostas, incluindo os valores iniciais de E, coeficiente de Poisson, catálogo de varões e limites. Os campos não conhecidos devem ser preenchidos explicitamente pelo projetista. O módulo vertical, atrito e rigidez horizontal não se deduzem automaticamente de sigma_adm. A resistência ELU não é automaticamente multiplicada a partir da pressão admissível. Cota inicial da escavação medida acima do topo comum. Justificar o limite de espessura adotado para o aterro.
 
- Combinações: especificar ELU por IDs/intervalos, ELS-CAR e ELS-QP no projeto (ELS-FREQ opcional). Para C1/C2 distintos, usar explicit_da1 no cadastro, atribuir conjuntos disjuntos e declarar a referência de geração. No modo all_both os efeitos ELU são reutilizados; não se demonstra DA1.
- Malha: definir passo de malha e divisões de placas independentes. Acrescentar níveis/refinamentos no editor estruturado quando necessário; não pressupor convergência física de tensões locais.
- Áreas de carga: só propor após confirmar secções físicas no cadastro. Rever os polígonos, sobretudo paredes, auxiliares, pilares de bordo. Sem áreas de carga completas, a triagem longitudinal fica não avaliada.
- Armaduras das sapatas: catálogo simétrico de uma camada por direção e face, com espaçamento mínimo nominal 100 mm. Para camadas adicionais, usar candidatos completos no editor avançado; definir as quatro faces e a profundidade dos eixos medida a partir da face. O menor As entre candidatos que satisfazem as triagens nas malhas fornecidas é selecionado. Não é uma otimização global. Sem solução, rever catálogo/solicitações; não adotar armadura automaticamente.
- Editor avançado: abrir objetos e listas, editar valores numéricos/texto, adicionar/remover elementos. Permite conservar e editar configurações importadas, partições, sementes com referencial explícito, contornos de punçoamento e opções locais. As geometrias WKT estão em coordenadas globais de planta, em metros. O modelo não infere os contornos críticos a partir dos IDs dos nós.
- Guardar como novo ficheiro de configuração. Não substituir o projeto. Escolher uma nova pasta de resultados e Calcular e exportar.

## 4. Vigas de equilíbrio

1. Gere ou abra a configuração do estudo e escolha **Vigas…**. Selecione as vigas a analisar. Os valores introduzidos serão comuns à seleção.
2. Confirme o recobrimento nominal, o diâmetro do estribo, a dimensão máxima do agregado e o espaçamento entre eixos. O mínimo é 100 mm. Indique os diâmetros longitudinais separados por espaços. Inclua Ø32 apenas em casos excecionais.
3. Defina o máximo de disposições a verificar. Com 1, a análise detalha a primeira disposição que ultrapassa a triagem N–My e as reservas longitudinais. Um limite superior permite procurar alternativas. Atingir esse limite sem seleção deixa a verificação em aberto.
4. Para verificar N–My–Mz por amostragem, indique de 1 a 40 divisões. Em branco, o equilíbrio biaxial fica por avaliar. Aumentar as divisões e o número de tentativas pode prolongar o cálculo.
5. Se aplicável, permita o terceiro ramo interior para corte ou a segunda camada alinhada. O mínimo entre eixos também se aplica na vertical. A torção requer a cinta exterior fechada. Verifique a amarração, os cruzamentos e a execução.
6. Escolha **Aplicar às selecionadas**, reveja os parâmetros e guarde a configuração. **Desativar nas selecionadas** remove a triagem dessas vigas sem alterar a geometria.

Consulte na síntese HTML e no XLSX as tabelas de vigas disponíveis. Reveja os motivos de rejeição e os resultados das secções condicionantes. Uma disposição apresentada para diagnóstico não implica seleção. Os ELS das vigas utilizam N e My concomitantes. Ficam por avaliar o efeito de Mz em serviço, as flechas, a fluência e a retração. Na face com duas camadas, a estimativa de fendilhação considera apenas o aço exterior na taxa efetiva e despreza a contribuição do betão tracionado. A triagem não certifica o dimensionamento.

## 5. Resultados e exportação
Consultar o dashboard ou PDF, HTML, XLSX e JSON. A memória apresenta planta, envolventes de pressão CAR/ELU e assentamento QP, dados geométricos, fichas, armaduras, esforços das vigas e medições. Os mapas são máximos nodais por triângulo na malha indicada, não um estado concomitante. A tabela global considera todas as malhas. As folhas de verificações identificam os estados governantes, caso, variante, malha e secção; N/M são concomitantes. Diagnósticos locais são apresentados quando calculados. Não interpretar ausência de folha como aprovação.
 
## 6. Interpretação dos resultados

A tabela Condicionantes em Excel e HTML e o quadro global em PDF identificam a combinação, a variante e a malha de cada máximo. A utilização corresponde ao quociente entre o máximo e o limite introduzido. Consulte as três linhas por fundação para distinguir a pressão em serviço, a pressão em ELU e o assentamento quase permanente. Cada mapa usa a escala da malha indicada. A cor mais intensa pode ocorrer abaixo do limite.

Se a exportação falhar, corrija a causa e repita para o mesmo destino novo. As pastas existentes continuam protegidas contra substituição.

### Consulta por região

Em **Resultados → Verificações**, selecione a região. A primeira linha corresponde à maior utilização entre as verificações longitudinais disponíveis. Consulte o caso, a variante, a malha e a secção da mesma linha. O momento final inclui o acréscimo indicado na coluna ΔM. O desvio em micrómetros identifica o lado avaliado quando a secção coincide com uma aresta. Um travessão indica uma parcela indisponível ou não aplicável.

Antes de calcular, use **Comparar malhas** para consultar o registo sem alterar o projeto. A opção **JSON** mantém o número de processos definido na configuração. A seleção de 1 a 4 processos aplica-se à execução corrente. A utilização de vários processos pode exigir mais memória.

Para obter resultados com os campos da versão atual, recalcular o estudo numa nova pasta.

### Consulta de vigas nos resultados

No separador Vigas, selecione a viga para consultar os critérios de cada tentativa. O filtro de pendências inclui as vigas sem verificação biaxial e as que não foram configuradas. Uma célula de seleção vazia indica que não há disposição conjunta a apresentar. A tabela inferior conserva os diagnósticos da pesquisa automática. Os resultados de triagem exigem revisão pelo projetista.

## 7. Âmbito de aplicação
Análise elástica de cascas ASDShellT3 e vigas Timoshenko, contacto unilateral e atrito elástico limitado por Coulomb, sem histórico constitutivo; sem apoio de solo sob vãos livres de viga. Flexão composta e fendilhação/limites de tensões CAR/QP em secções físicas; corte médio B e diagnósticos opcionais de interfaces e punçoamento, não demonstração integral de regiões D. Pressões e assentamentos com parâmetros e limites assumidos. Amarrações, sobreposições, arranques, compatibilidade executiva integral, verificação integral das vigas e caracterização geotécnica fora deste âmbito. Não emitir aprovação de projeto automaticamente. O projetista verifica o enquadramento regulamentar, ações, parâmetros, resistência do terreno e validade dos modelos. Referências: NP EN 1992-1-1 e NP EN 1997-1 (primeira geração e Anexos Nacionais aplicáveis).

## 8. Resolução de problemas
Não substituir uma instalação anterior. Reinstalar dependências pelos scripts; usar Diagnosticar_OpenSeesPy_Windows.bat se o motor não arrancar. O registo da janela informa erros e cancelamento. Resultados parciais não devem ser usados. 

