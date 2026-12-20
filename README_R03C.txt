FOOTINGSEC7 v3.1.0 | R03C

Distribuição Windows x64. O executável é um lançador, não um binário
autónomo. Python 3.12 x64 e OpenSeesPy são instalados separadamente.

1. Extrair o ZIP integralmente para uma pasta nova.
2. Instalar Python 3.12 x64 e Microsoft Visual C++ Redistributable x64.
3. Executar Instalar_FootingsEC7_Windows.bat.
4. Executar Instalar_OpenSeesPy_Windows.bat e aceitar os termos aplicáveis.
5. Abrir FootingsEC7.exe para editar o cadastro, importar reações e guardar
   o projeto. No menu Ficheiro, selecionar Estudo integrado R03C.
   Em alternativa, Iniciar_R03C_Windows.bat abre diretamente a janela R03C.
6. Selecionar o projeto e Criar / editar... para gerar e rever parâmetros.
   Guardar configuração, escolher nova pasta de resultados e calcular.

Exemplo: examples/synthetic-project.json e examples/synthetic-settings.json.
Consultar MANUAL_R03C.md para parâmetros, configurações e limitações.
A edição de JSON à mão não é necessária. Os valores do exemplo não são
parâmetros recomendados para qualquer obra.

ÂMBITO
Análise MEF elástica, contacto unilateral, flexão composta, ELS, corte B e
diagnósticos simplificados de punçoamento e regiões D quando configurados.
Em Vigas…, configurar a triagem preliminar das armaduras. Rever as hipóteses
no manual. Ficam por verificar as amarrações, as sobreposições, os arranques
e a compatibilidade executiva. A tensão admissível não demonstra DA1.
A versão do software não constitui aprovação regulamentar de um projeto.
O projetista valida os dados, modelos, resultados e hipóteses.

Não são redistribuídas wheels, DLL do motor ou dados reais de projetos.
BUILD.json identifica o commit; SHA256SUMS.txt permite verificar integridade.
Repositório: https://github.com/lutondatomalela/FootingsEC7
