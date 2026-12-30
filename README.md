<p align="center">
  <img src="footingsec7/FootingsEC7_icon.png" alt="FootingsEC7" width="100">
</p>

<h1 align="center">FootingsEC7</h1>

<p align="center">
  <strong>Análise e dimensionamento de fundações superficiais</strong><br>
  Eurocódigo 7 · Eurocódigo 2
</p>

<p align="center">
  <a href="https://github.com/lutondatomalela/FootingsEC7/releases/latest"><img alt="Versão" src="https://img.shields.io/github/v/release/lutondatomalela/FootingsEC7?color=31566b&label=versão"></a>
  <img alt="Plataforma" src="https://img.shields.io/badge/Windows-x64-555555">
  <img alt="Python" src="https://img.shields.io/badge/Python-3.12-555555">
</p>

<p align="center">
  <a href="https://github.com/lutondatomalela/FootingsEC7/releases/latest"><strong>Descarregar</strong></a> ·
  <a href="docs/FootingsEC7_Manual_Utilizacao_v3.5.0_Rev07.pdf">Guia de utilização</a> ·
  <a href="docs/README.md">Documentação</a> ·
  <a href="CHANGELOG.md">Histórico de versões</a>
</p>

## Apresentação

O FootingsEC7 é uma aplicação de apoio à análise geotécnica e ao dimensionamento estrutural de fundações superficiais em betão armado. Integra a modelação de sapatas e vigas de equilíbrio, a análise da interação solo–estrutura por elementos finitos e a avaliação de resultados em estados limites últimos (ELU) e de utilização (ELS).

A aplicação tem como referência a primeira geração da NP EN 1997-1 (Eurocódigo 7) e da NP EN 1992-1-1 (Eurocódigo 2), incluindo os Anexos Nacionais aplicáveis às verificações implementadas.

## Funcionalidades

| Área | Descrição |
|---|---|
| Modelação | Sapatas isoladas, combinadas e corridas, fundações de núcleos e vigas de equilíbrio. |
| Análise estrutural | Modelo integrado de placas e vigas por elementos finitos, com contacto unilateral e atrito limitado na interface com o solo. |
| Resultados geotécnicos | Distribuição de pressões de contacto e avaliação de assentamentos com base nos parâmetros do terreno introduzidos. |
| Verificações estruturais | Avaliações simplificadas de flexão, interação N–M, esforço transverso e fendilhação; diagnósticos opcionais de punçoamento e regiões D. |
| Armaduras | Seleção de soluções de armadura a partir de catálogos configuráveis. |
| Visualização e documentação | Mapas de resultados, medições, memória de cálculo e identificação das verificações condicionantes. |
| Exportação | Relatórios PDF e HTML, folhas de cálculo XLSX e dados JSON. |

A análise integrada utiliza elementos de casca ASDShellT3 e vigas de Timoshenko, através do motor de cálculo OpenSeesPy.

## Instalação

**Requisitos:** Windows x64, Python 3.12 x64 e Microsoft Visual C++ Redistributable x64.

1. Descarregar o ZIP da [versão oficial](https://github.com/lutondatomalela/FootingsEC7/releases/latest) e extrair todo o conteúdo.
2. Instalar os requisitos indicados acima.
3. Executar `Instalar_FootingsEC7_Windows.bat`.
4. Executar `Instalar_OpenSeesPy_Windows.bat`.
5. Abrir `FootingsEC7.exe`.

A primeira instalação requer acesso à Internet. Manter o executável na pasta da aplicação.

Consultar as [instruções de instalação](README_R03C.txt) para informação complementar e resolução de problemas. Os ficheiros SHA-256 estão disponíveis na página da respetiva versão.

## Fluxo de trabalho

1. Definir a geometria das fundações e importar as reações da superestrutura.
2. Guardar o projeto e abrir **Ficheiro > Estudo integrado R03C**.
3. Configurar materiais, parâmetros geotécnicos, combinações de ações, malhas e critérios de armadura.
4. Guardar a configuração, selecionar a pasta de resultados e executar **Calcular e exportar**.
5. Analisar as distribuições de esforços, pressões e assentamentos, as verificações e as soluções de armadura.

## Documentação e exemplos

| Recurso | Acesso |
|---|---|
| Guia de utilização ilustrado | [Consultar PDF](docs/FootingsEC7_Manual_Utilizacao_v3.5.0_Rev07.pdf) |
| Guia rápido | [Consultar](docs/GUIA_RAPIDO_V3.md) |
| Manual técnico | [Consultar](MANUAL_R03C.md) |
| Exemplo de cálculo com relatórios | [Descarregar ZIP](https://github.com/lutondatomalela/FootingsEC7/raw/main/docs/examples/FootingsEC7_v3.0.0_Exemplo_Executado.zip) |
| Ficheiros do exemplo | [Projeto JSON](docs/examples/synthetic-project.json) · [Configuração JSON](docs/examples/synthetic-settings.json) |
| Notas da versão | [Consultar](RELEASE_NOTES.md) |

O manual ilustrado da versão 3.5.0 inclui os ficheiros do exemplo de sapata isolada. O ZIP de relatórios conserva os resultados de referência da versão 3.0.0.

## Âmbito de aplicação

O modelo integrado considera placas retangulares com topo comum, propriedades uniformes por componente e contacto elástico unilateral com atrito limitado, sem apoio do terreno sob os vãos livres das vigas.

As verificações locais são simplificadas e não abrangem o dimensionamento regulamentar integral das vigas, das amarrações, sobreposições e arranques, nem a compatibilidade executiva completa. A verificação de pressões a partir de uma tensão admissível não demonstra, por si só, a resistência geotécnica em ELU nem a Abordagem de Cálculo 1 do Eurocódigo 7.

A utilização dos resultados em projeto pressupõe a validação, pelo projetista, das ações, dos parâmetros geotécnicos, dos modelos de cálculo e das verificações aplicáveis.

## Dependências e direitos de utilização

O motor OpenSeesPy é instalado separadamente. Aplicam-se os respetivos termos de utilização: [OpenSeesPy](https://openseespydoc.readthedocs.io/en/latest/) e [OpenSees](https://opensees.github.io/OpenSeesDocumentation/developer/license.html).

O código próprio permanece sujeito aos direitos do respetivo titular.

---

**FootingsEC7** · Desenvolvido por [Lutonda Tomalela](https://github.com/lutondatomalela).
