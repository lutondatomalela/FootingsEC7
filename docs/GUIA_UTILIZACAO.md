## Fluxo de cálculo integral (v2.1)

Na aba Geometria e materiais, confirme as alterações antes de mudar de fundação. O botão não executa o motor de cálculo. Os materiais são comuns e confirmar invalida conservadoramente os resultados guardados. Guarde o JSON.

Na planta ou na síntese use Projeto completo. O diálogo lista candidatos a ligação (sobreposição, bordo comum, proximidade), sem seleção automática. Só confirme continuidade real e coplanar, com armadura e ligação construtiva adequadas. Para os membros novos introduza ks, kt, μ e origem; os valores existentes são preservados. Escolha explicitamente a malha comum dos conjuntos reunidos. A recusa de continuidade em sobreposições coplanares deixa os modelos afetados bloqueados até revisão geométrica. As proximidades não criam ligação. Cancelar não grava alterações.

A síntese de projeto apresenta cada elemento pelos nomes originais. Uma união física tem uma linha de resposta única além das identificações dos membros, sem duplicação da reação. Abra a memória do elemento/conjunto com duplo clique. Use XLSX/PDF/HTML na síntese para a memória do modelo selecionado; Projeto ZIP exporta as memórias atuais, reutilizando resultados em memória após verificar assinatura dos dados. Os detalhes avançados continuam acessíveis nas vistas próprias. O cálculo completo não redimensiona e não é aprovação EC2/EC7.

# FootingsEC7 — Guia de utilização

A ferramenta é experimental. Utilize as verificações **VERIFICAR** e **NÃO AVALIÁVEL** como bloqueios, não como aprovação estrutural ou geotécnica.

## Instalação

Windows, Python 3.12: instalar `requirements.txt`, `requirements-opensees-optional.txt` e, quando necessário, `requirements-viewer-optional.txt`. Executar `py -3.12 FootingsEC7.py`.

## Combinações DA1

Na aba **Ações**, registe as famílias C1 e C2 provenientes de combinações estruturais **A1 e A2 independentes**; inclua a identificação do modelo de cálculo e o respetivo relatório. A criação de etiquetas diferentes para uma mesma ação genérica não satisfaz este requisito.

## Navegação

1. **Projeto** — Identificar projeto, autor e guardar revisão JSON.
2. **Ações** — Importar coordenadas e reações, classificar combinações ELU e ELS; verificar sinais e unidades.
3. **Terreno** — Definir dados geotécnicos e origem, não confundir `σadm` e rigidez.
4. **Geometria** — Definir dimensões e materiais da tipologia selecionada.
5. **ELS / camadas** — Introduzir estratigrafia e parâmetros deformacionais quando aplicável.
6. **Fundações** — Selecionar, editar ou criar fundações na planta. Para o conjunto sapata–viga–sapata, selecionar dois nós e criar **Viga de equilíbrio**.
7. **Resultados** — Consultar primeiro a **Síntese geral**. Usar filtros para localizar casos; «Ver detalhe da tipologia» abre a verificação completa.
8. **OpenSeesPy 3D** — Inspecionar modelo/pressões/assentamentos/forças de viga, se os resultados forem compatíveis e o solver tiver sido executado.

## Importação de reações lineares — sapatas corridas e núcleos

Abra o JSON do projeto (ou mantenha `INFO_SAPATAS.txt` junto do CSV de reações).
Na aba **Fundações**, clique em **Importar reações por metro…**, selecione o ficheiro CSV/XLSX e escolha **o nome da fundação**. O assistente carrega os IDs do cadastro automaticamente, assinalando os ausentes ou inválidos.
Na etapa 1 escolha a tipologia, os IDs e, se desejar, filtre por número ou
introduza IDs diretamente. Na etapa 2 confirme os casos ELS e os sinais.
Para um núcleo **ou corrida com vários IDs**, associe coordenadas dos extremos e espessura de cada troço
ao seu ID dentro da própria janela. Só depois clique em **Importar para a
fundação**. A aplicação preserva os dados quando cancela.

A tabela contém **kN/m** e **kNm/m** e não permite inferir a geometria real
de um núcleo sem planta e coordenadas confirmadas. Reveja as dimensões B/L
antes de calcular. Consulte `GUIA_IMPORTACAO_REACOES.md`.

## Cálculo do conjunto

1. Registe as sapatas e as respetivas geometrias na planta.
2. Selecione os dois nós extremos e clique **Viga de equilíbrio**. Confirme designação, secção e parâmetros geotécnicos no editor simples. A geometria dos apoios é reutilizada; opções especiais estão em **Avançado**.
3. Repita apenas para cada viga física. Não crie redes locais adicionais. Para o contacto comum, selecione uma sapata ligada e use **Opções avançadas → Estimar contacto do conjunto…**. Valores de ks diferentes exigem justificação manual; não se calcula uma média.
4. Selecione qualquer sapata ou viga ligada e clique **Calcular**. O programa reúne todas as ligações diretas e indiretas, sem duplicar sapatas, ações ou vigas. Em redes incompatíveis ou geometrias manuais alteradas, exige revisão explícita. Limite experimental: 20 fundações (validado neste ensaio com nove).
5. A vista normal do cadastro mostra as entidades físicas; os modelos automáticos e alternativas antigas equivalentes ficam em **Mostrar modelos de análise**. A vista avançada permite calcular explicitamente uma alternativa; não a incorpora no conjunto físico.

Um estado **EXECUTADO — VERIFICAR** refere-se ao motor de elementos finitos e não à segurança GEO/STR/ELS; o estado global do conjunto não ultrapassa **VERIFICAR**. Em caso de solver não convergente ou ações não suportadas, não são apresentados campos de pressão/deformada numérica.

## Visualizador 3D

- «Malha 3D»: geometria real do modelo, mesmo sem análise MEF.
- «Pressão de contacto (kPa)»: valores nodais apenas de análise OpenSeesPy concluída, vinculados à malha.
- «Assentamento (mm)»: deslocamento vertical, com deformada visual amplificada por 10 (indicação explícita na figura).
- «Viga — My», «Viga — Vz», «Viga — T»: pontos dos extremos de elementos, sem supor uma distribuição contínua entre pontos.
- «Esforços locais da viga»: tabela `N, Vy, Vz, T, My, Mz` por elemento e extremo i/j.

O eixo global `Z` é positivo para cima e as unidades são as indicadas nos cabeçalhos. A aba não calcula verificações EC2 adicionais nem aprova as duas sapatas.

## Resultados e exportação

A **Síntese geral** usa os mesmos nomes de campos para todas as tipologias. O filtro «Condicionantes agrupadas» remove apenas a repetição na apresentação, nunca dos cálculos. O filtro «Todos» lista os registos individuais, preservando o caso/combinação de origem.

Na aba **Conjuntos · 3D**, a síntese apresenta pressões e deslocamentos ELS e esforços ELU das vigas, apenas das variantes numericamente aceites. Selecione uma combinação para detalhe concomitante; o relatório técnico completo e as auditorias permanecem acessíveis. Os botões de exportação XLSX/PDF/HTML referem-se ao conjunto apresentado. PDF/HTML são relatórios de síntese (HTML inclui esforços concomitantes); XLSX contém também os dados nodais, cargas, elementos de placa, cortes e auditorias. Nenhum destes documentos constitui dimensionamento integral EC2/EC7 do conjunto.

A exportação do projeto exclui as memórias isoladas das fundações ligadas e as alternativas redundantes; o índice identifica todos os registos, incluindo os omitidos. O JSON conserva configurações e estados históricos, não o resultado numérico integral; após abrir um projeto, clique **Calcular** antes de exportar o resultado ativo. A exportação integral de elementos registados continua a recalcular os dados atuais.

## Aviso importante — rigidez do terreno

Uma rigidez `ks` introduzida na unidade errada pode gerar assentamentos incompatíveis com a hipótese de pequenas deformações. O programa assinala valores superiores à espessura da sapata como **alerta de plausibilidade**, não como limite normativo. Os valores devem ser confrontados com o estudo geotécnico, com a tolerância de movimentos da estrutura e com a sensibilidade dos resultados aos parâmetros.

### Importação em lote de paredes

Em **Confirmar ações e geometria**, pode exportar um modelo CSV das paredes com uma linha por ID. O modelo contém `ID;X1;Y1;X2;Y2;ESPESSURA`, em metros e coordenadas **locais** da fundação. Preencha as coordenadas reais e reimporte o ficheiro. Consulte **Ver planta XY** para confirmar o traçado. Um nó georreferenciado não equivale a um comprimento tributário conhecido.

Se a sapata corrida tiver pilares concentrados, não calcule usando apenas a tabela linear; é preciso associar também as ações nodais desses pilares. IDs em falta ou `N/A` bloqueiam a seleção completa.
