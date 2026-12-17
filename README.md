# FootingsEC7 v3.0.0

Ferramenta de apoio ao cálculo de fundações superficiais segundo NP EN 1997-1 e NP EN 1992-1-1 (primeira geração, Anexos Nacionais aplicáveis). A v3.0.0 consolida a base computacional R03C: análise elástica, verificações simplificadas e resultados rastreáveis. A versão do software **não constitui aprovação regulamentar de um projeto**.

## Funcionalidades
- Cadastro de sapatas isoladas, combinadas, corridas, núcleos e vigas de equilíbrio.
- Modelo R03C: cascas ASDShellT3 e vigas de Timoshenko, malha física, espessuras variáveis, interfaces distribuídas e contacto unilateral com atrito limitado.
- Triagem N–M, tensões e fendilhação em CAR/QP, corte em regiões B e diagnósticos opcionais de punçoamento e regiões D.
- Configuração por formulário e editor estruturado, seleção finita de armaduras em várias malhas, dashboard, mapas, medições e memória de cálculo.
- Exportação PDF, HTML, XLSX e JSON.

## Windows x64

[Descarregar a distribuição na página Releases](https://github.com/lutondatomalela/FootingsEC7/releases). Extrair o ZIP integralmente, instalar Python 3.12 x64 e Visual C++ Redistributable x64, executar Instalar_FootingsEC7_Windows.bat e Instalar_OpenSeesPy_Windows.bat. O EXE é um lançador nativo que usa as dependências separadamente instaladas; não mover apenas o executável. Primeira instalação requer Internet. O motor é obtido diretamente do PyPI mediante aceitação dos termos aplicáveis e não é redistribuído.

Abrir FootingsEC7.exe para editar e guardar o projeto; Ficheiro > Estudo integrado R03C ou Iniciar_R03C_Windows.bat. Selecionar o projeto, Criar / editar..., rever parâmetros, guardar configuração e calcular. O ZIP inclui um exemplo sintético. Consultar [manual de utilização](MANUAL_R03C.md), [instalação](README_R03C.txt) e [changelog](CHANGELOG.md).

## Documentação e exemplo prático

- [Guia rápido de utilização e resultados do exemplo sintético executado](docs/GUIA_RAPIDO_V3.md).
- Ficheiros reproduzíveis: [projeto JSON](docs/examples/synthetic-project.json) e [configuração R03C JSON](docs/examples/synthetic-settings.json).
- [Distribuição oficial v3.0.0](https://github.com/lutondatomalela/FootingsEC7/releases/tag/v3.0.0).

## Âmbito e limitações
O modelo R03C não equivale a uma verificação integral de todas as situações EC2/EC7. Geometria de topo comum e placas retangulares, propriedades uniformes por componente, contacto elástico unilateral limitado por Coulomb, sem histórico constitutivo ou apoio do solo sob vãos livres de viga. As verificações locais são simplificadas; quando faltam dados, não emitir aprovação. Sem dimensionamento resistente das vigas, amarrações, sobreposições, arranques ou compatibilidade executiva integral. Pressões e assentamentos são avaliados segundo parâmetros introduzidos; sigma_adm não demonstra resistência ELU ou DA1. A responsabilidade de validar as ações, solo, modelos e resultados é do projetista. O percurso histórico permanece acessível e não substitui a metodologia R03C.

## Validação e distribuição
Os workflows executam testes sintéticos com o motor real, compilação e ensaios do lançador em Windows, incluindo instalação limpa do ZIP. Os arquivos de investigação e os dados de projetos reais não integram a distribuição. Não são redistribuídas wheels/DLL do motor. Consultar os [termos do OpenSeesPy](https://openseespydoc.readthedocs.io/en/latest/) e do [OpenSees](https://opensees.github.io/OpenSeesDocumentation/developer/license.html). Este repositório não concede direitos sobre dependências de terceiros. O código próprio mantém os direitos do titular; não é adicionada uma licença de terceiros nem uma nova autorização de redistribuição.
