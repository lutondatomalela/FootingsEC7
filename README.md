# FootingsEC7 v2.2.1-candidate

Ferramenta de apoio ao cálculo de fundações superficiais segundo NP EN 1997-1 e NP EN 1992-1-1 (primeira geração, Anexos Nacionais portugueses). **Pré-release de desenvolvimento. Não constitui qualificação integral do dimensionamento nem aprovação de um projeto.**

## Âmbito

- Sapatas isoladas, combinadas, corridas, de núcleo e conjuntos de sapatas com vigas de equilíbrio.
- Contacto solo–estrutura através do OpenSeesPy, exportação XLSX, HTML e PDF; pesquisa e filtragem da síntese do projeto.
- Esquemas com sapatas, vigas, pilares e paredes; quadros de armaduras com distinção entre propostas e disposições efetivamente adotadas.
- Otimização dos graus de liberdade auxiliares do contacto, cache opcional e execução por processos independentes no motor experimental.

## Instalação e execução

Recomenda-se Python 3.12 x64. No Windows, executar `Instalar_OpenSeesPy_Windows.bat` e `Iniciar_FootingsEC7_Windows.bat`, ou instalar diretamente:

```powershell
py -3.12 -m venv .venv
.venv\Scripts\python.exe -m pip install -r requirements.txt -r requirements-opensees-optional.txt
.venv\Scripts\python.exe FootingsEC7.py
```

Para a compilação privada Windows x64, com o Microsoft Visual C++ Redistributable instalado, selecionar Python 3.12 x64 e executar:

```powershell
powershell -ExecutionPolicy Bypass -File packaging/build_windows.ps1 -Python .venv\Scripts\python.exe
```

O script executa a regressão e gera a distribuição PyInstaller *one-dir* com o ícone e um ensaio do executável real. Conservar `_internal` junto a `FootingsEC7.exe`. Consultar [os critérios de fecho](docs/FECHO_RELEASE.md). Não se publica automaticamente um binário; a redistribuição do motor depende das condições da sua licença.

## Referências

EC2 §3.1.6, §3.2.7, §6.1–6.5, §7.2–7.3, §8.3–8.4 e §9.8.2. EC7 §2.4.7.3.4.2 (DA1), §6.5, §6.6 e Anexo D, quando aplicável. Consultar a documentação em `docs/`.

## Limitações

A formulação contínua T3 mantém-se experimental, sem autorização para dimensionamento. A convergência física, a recuperação dos esforços locais, a compatibilização de armaduras, as regiões D e as verificações regulamentares ainda não qualificadas não são convertidas em estados OK. A resistência de cálculo do terreno não se deduz automaticamente da tensão admissível. É indispensável a apreciação do engenheiro projetista. Os dados privados e arquivos de auditoria de projetos não integram a distribuição.

OpenSeesPy é uma dependência de terceiros: consultar [as condições de utilização e redistribuição](https://openseespydoc.readthedocs.io/en/latest/). O presente repositório não concede direitos sobre essas dependências. A licença de distribuição do código próprio deverá ser explicitada pelo titular.
