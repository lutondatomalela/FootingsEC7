# FootingsEC7 — Guia rápido

Aprenda a configurar, calcular e consultar os resultados de uma sapata isolada. Para informação complementar, consulte o [manual de utilização](../MANUAL_R03C.md). Consulte também o [manual ilustrado da versão 3.5.0](FootingsEC7_Manual_Utilizacao_v3.5.0_Rev07.pdf).

## 1. Instalação

Descarregar o ZIP Windows x64 na página Releases e extrair integralmente para uma pasta nova. Instalar Python 3.12 x64 e Microsoft Visual C++ Redistributable x64. Executar `Instalar_FootingsEC7_Windows.bat` e `Instalar_OpenSeesPy_Windows.bat`, respeitando os termos aplicáveis ao motor. O EXE é um lançador, não um binário autónomo. Consultar [README_R03C.txt](../README_R03C.txt).

## 2. Preparação do estudo

1. Abrir `FootingsEC7.exe` para editar o cadastro, importar reações e guardar o projeto.
2. Abrir **Ficheiro > Estudo integrado R03C**, ou executar `Iniciar_R03C_Windows.bat`.
3. Para reproduzir o exemplo oficial, selecionar [synthetic-project.json](examples/synthetic-project.json) como projeto e [synthetic-settings.json](examples/synthetic-settings.json) como configuração.
4. Em estudos novos, usar **Criar / editar…**; rever geometria, materiais, parâmetros do solo, combinações, malha, áreas físicas de carga e catálogo longitudinal. Guardar a configuração em ficheiro distinto do projeto. Para reproduzir os resultados de referência, manter os ficheiros originais.
5. Escolher uma nova pasta de resultados e clicar em **Calcular e exportar**. Não utilizar resultados parciais de cálculos cancelados ou falhados.

O [arquivo do exemplo executado](https://github.com/lutondatomalela/FootingsEC7/raw/main/docs/examples/FootingsEC7_v3.0.0_Exemplo_Executado.zip) inclui os relatórios de cálculo.

## 3. Dados do exemplo

Sapata isolada P, 2,00 × 2,00 × 0,60 m, carga centrada. Betão C30/37, aço com fyk = 500 MPa, recobrimento adotado de 50 mm. Módulo vertical de reação de 16 000 kN/m³, atrito de 0,5 e rigidez horizontal de 10 000 kN/m³. Malha independente com oito divisões por direção; área física de carga de 0,40 × 0,40 m explicitamente configurada. Os valores são hipóteses ilustrativas, não recomendações geotécnicas.

| Caso | Classe | FZ (kN) |
|---|---|---:|
| a | ELU | 300 |
| c | ELS-CAR | 200 |
| q | ELS-QP | 150 |

As ações são previamente combinadas e referidas ao topo da fundação. O modo `all_both` reutiliza os efeitos ELU e não demonstra DA1.

## 4. Resultados de referência

Os resultados seguintes permitem comparar os valores obtidos no exemplo de referência.

| Grandeza | Resultado numérico | Limite adotado | Utilização |
|---|---:|---:|---:|
| Pressão CAR | 72,5167 kPa | 400 kPa | 18,13% |
| Pressão ELU | 105,4451 kPa | 600 kPa | 17,57% |
| Assentamento QP | 3,7461 mm | 25 mm | 14,98% |

Candidato longitudinal selecionado: X16/125_Y16/125 (Ø16/125 mm nas duas direções, no catálogo configurado). A solução corresponde a uma avaliação simplificada. O limite de pressão ELU é uma hipótese explicitamente introduzida, não uma resistência de cálculo demonstrada. Volume de betão: 2,40 m³; regularização: 0,20 m³; escavação: 4,20 m³; cofragem: 4,80 m², segundo as hipóteses de medição do exemplo.

## 5. Consulta e exportação

Selecionar **Consultar resultados…**. Em **Planta e mapas**, escolher a implantação, pressão ELS-CAR, pressão ELU ou assentamento ELS-QP. Os mapas são envolventes nodais máximas por triângulo numa malha identificada, não campos concomitantes. Consultar as abas Fundações, Armaduras, Medições e Âmbito.

O programa gera:
- `R03C_memoria_estudo.pdf`
- `R03C_resultados.xlsx`
- `R03C_sintese.html`
- `R03C_resultados.json`

## 6. Limitações

A análise elástica e as triagens simplificadas exigem verificação complementar do projetista. Os diagnósticos de punçoamento e regiões D dependem da configuração e não constituem demonstração integral. Amarrações, sobreposições, arranques, compatibilidade executiva integral e dimensionamento integral das vigas exigem verificações próprias. Cabe ao projetista verificar as ações, hipóteses, resistência do terreno, assentamentos e pormenorização.

[Descarregar a versão atual](https://github.com/lutondatomalela/FootingsEC7/releases/latest) · [Documentação](README.md)
