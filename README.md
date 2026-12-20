<p align="center">
  <img src="footingsec7/FootingsEC7_icon.png" alt="FootingsEC7" width="100">
</p>

<h1 align="center">FootingsEC7</h1>

<p align="center"><strong>Análise e apoio ao dimensionamento de fundações superficiais</strong><br>
NP EN 1997-1 · NP EN 1992-1-1<br>
Versão 3.1.0 — R03C</p>

<p align="center">
  <a href="https://github.com/lutondatomalela/FootingsEC7/releases/tag/v3.1.0"><img alt="Versão" src="https://img.shields.io/badge/versão-v3.1.0-31566b"></a>
  <img alt="Plataforma" src="https://img.shields.io/badge/Windows-x64-555555">
  <img alt="Python" src="https://img.shields.io/badge/Python-3.12-555555">
</p>

## Descarregar

| Recurso | Descrição | Acesso |
|---|---|---|
| **FootingsEC7 v3.1.0** | Distribuição oficial Windows x64 | [Descarregar ZIP](https://github.com/lutondatomalela/FootingsEC7/releases/download/v3.1.0/FootingsEC7_v3.1.0_Windows_x64.zip) |
| **Guia de utilização ilustrado — Rev. 02** | Instalação, interface, configuração, cálculo e interpretação de resultados | [Consultar PDF](docs/FootingsEC7_v3.0.0_Guia_Utilizacao_Rev02.pdf) · [Descarregar](https://github.com/lutondatomalela/FootingsEC7/raw/main/docs/FootingsEC7_v3.0.0_Guia_Utilizacao_Rev02.pdf) |
| **Exemplo prático executado** | Entradas, relatórios, capturas e registos de execução | [Descarregar ZIP](https://github.com/lutondatomalela/FootingsEC7/raw/main/docs/examples/FootingsEC7_v3.0.0_Exemplo_Executado.zip) |
| Integridade | SHA-256 da distribuição oficial | [SHA256SUMS.txt](https://github.com/lutondatomalela/FootingsEC7/releases/download/v3.1.0/SHA256SUMS.txt) |

[Releases](https://github.com/lutondatomalela/FootingsEC7/releases) · [Documentação](docs/README.md) · [Histórico de alterações](CHANGELOG.md)

## Novidades da versão 3.1.0

Na configuração do estudo R03C, escolha **Vigas…** para pesquisar armaduras de equilíbrio. Pode ativar uma segunda camada, um terceiro ramo para corte e a verificação de flexão desviada por amostragem. No separador **Vigas**, consulte as tentativas e filtre as pendências. A triagem é preliminar. Consulte o [manual atualizado](MANUAL_R03C.md).

O guia ilustrado e o exemplo executado referem-se à versão 3.0.0. A metodologia de cálculo R03C mantém-se. Consulte as [notas da versão](RELEASE_NOTES.md).

## 1. Apresentação

O FootingsEC7 é uma ferramenta de apoio ao cálculo de fundações superficiais segundo a primeira geração dos Eurocódigos 7 e 2 e os Anexos Nacionais aplicáveis. A v3.0.0 consolida a base computacional R03C, com análise elástica, verificações simplificadas e resultados rastreáveis.

**O programa não constitui aprovação regulamentar de um projeto nem autorização de execução.**

## 2. Funcionalidades

| Área | Funcionalidades |
|---|---|
| Cadastro | Sapatas isoladas, combinadas, corridas, núcleos e vigas de equilíbrio |
| Análise | Elementos finitos com cascas ASDShellT3 e vigas de Timoshenko; malha física, espessuras variáveis, interfaces distribuídas e contacto unilateral com atrito limitado |
| Verificações | Triagem N–M, tensões e fendilhação em CAR/QP, corte em regiões B; diagnósticos opcionais de punçoamento e regiões D |
| Armaduras | Seleção finita de candidatos em várias malhas |
| Resultados | Dashboard, mapas de pressões e assentamentos, medições e memória de cálculo |
| Exportação | PDF, HTML, XLSX e JSON |

## 3. Instalação — Windows x64

1. Descarregar a distribuição oficial e extrair **todo o ZIP** para uma nova pasta.
2. Instalar Python 3.12 x64 e Microsoft Visual C++ Redistributable x64.
3. Executar `Instalar_FootingsEC7_Windows.bat`.
4. Executar `Instalar_OpenSeesPy_Windows.bat`, respeitando os termos aplicáveis ao motor.
5. Abrir `FootingsEC7.exe`.

O EXE é um lançador nativo que utiliza dependências instaladas separadamente. Não mover apenas o executável. A primeira instalação requer acesso à Internet. O motor OpenSeesPy é obtido diretamente do PyPI e não é redistribuído.

Em caso de dificuldade, consultar as [instruções de instalação](README_R03C.txt) e executar `Diagnosticar_OpenSeesPy_Windows.bat`.

## 4. Utilização

1. Editar o cadastro, importar as reações e guardar o projeto.
2. Selecionar **Ficheiro > Estudo integrado R03C** ou executar `Iniciar_R03C_Windows.bat`.
3. Selecionar o projeto e **Criar / editar…** para configurar o estudo.
4. Rever materiais, solo, combinações, malhas, áreas físicas de carga e catálogo longitudinal.
5. Guardar a configuração em ficheiro distinto, selecionar uma nova pasta de resultados e clicar em **Calcular e exportar**.
6. Consultar os resultados e validar os pressupostos e verificações antes da sua utilização em projeto.

Consultar o [guia ilustrado](docs/FootingsEC7_v3.0.0_Guia_Utilizacao_Rev02.pdf), o [guia rápido](docs/GUIA_RAPIDO_V3.md) e o [manual técnico R03C](MANUAL_R03C.md).

## 5. Exemplo prático e validação

O exemplo sintético permite reproduzir o cálculo de uma sapata isolada de 2,00 × 2,00 × 0,60 m. Foram executadas cinco variantes com OpenSeesPy 3.8.0 em Linux, pela CLI e pela interface gráfica.

| Grandeza | Resultado de referência | Limite adotado |
|---|---:|---:|
| Pressão ELS-CAR | 72,52 kPa | 400 kPa |
| Pressão ELU | 105,45 kPa | 600 kPa |
| Assentamento ELS-QP | 3,75 mm | 25 mm |

Os limites são hipóteses do exemplo, não recomendações geotécnicas. A triagem não demonstra DA1 nem conformidade regulamentar integral.

- [Projeto JSON](docs/examples/synthetic-project.json)
- [Configuração R03C JSON](docs/examples/synthetic-settings.json)
- [Exemplo executado, com relatórios](https://github.com/lutondatomalela/FootingsEC7/raw/main/docs/examples/FootingsEC7_v3.0.0_Exemplo_Executado.zip)
- [Descrição e resultados do exemplo](docs/GUIA_RAPIDO_V3.md#4-resultados-de-referência)

Os workflows incluem testes sintéticos com o motor real, compilação e ensaios do lançador em Windows, incluindo instalação limpa do ZIP.

## 6. Âmbito e limitações

O modelo R03C não equivale a uma verificação integral de todas as situações EC2/EC7. Considera geometria de topo comum e placas retangulares, propriedades uniformes por componente, contacto elástico unilateral limitado por Coulomb, sem histórico constitutivo ou apoio do solo sob vãos livres de viga.

As verificações locais são simplificadas. A verificação integral das vigas, amarrações, sobreposições, arranques e compatibilidade executiva integral estão fora do âmbito R03C. Pressões e assentamentos são avaliados segundo os parâmetros introduzidos; a tensão admissível não demonstra resistência ELU ou DA1. Cabe ao projetista validar as ações, a caracterização geotécnica, os modelos e os resultados. O percurso histórico permanece acessível e não substitui a metodologia R03C.

## 7. Organização do repositório

| Localização | Conteúdo |
|---|---|
| [docs/](docs/) | Guias e documentação de apoio |
| [docs/examples/](docs/examples/) | Ficheiros sintéticos e exemplo executado |
| [footingsec7/](footingsec7/) | Código-fonte e recursos da aplicação |
| [tests/](tests/) | Testes de regressão |
| [validacao/](validacao/) | Ferramentas de validação e empacotamento |
| [.github/workflows/](.github/workflows/) | Automação de validação e distribuição |
| Raiz | Lançador, instaladores, dependências e documentação técnica de distribuição |

## 8. Distribuição e direitos

Os arquivos de investigação e os dados de projetos reais não integram a distribuição. Não são redistribuídas wheels/DLL do motor.

Consultar os termos do [OpenSeesPy](https://openseespydoc.readthedocs.io/en/latest/) e do [OpenSees](https://opensees.github.io/OpenSeesDocumentation/developer/license.html). Este repositório não concede direitos sobre dependências de terceiros. O código próprio mantém os direitos do titular; não é adicionada uma licença de terceiros nem uma nova autorização de redistribuição.

---
**FootingsEC7 · v3.1.0 · R03C**  
[Repositório oficial](https://github.com/lutondatomalela/FootingsEC7)
