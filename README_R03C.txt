FootingsEC7 v3.5.0 | Windows x64

Análise de fundações superficiais e vigas de equilíbrio
Versão 3.5.0 para Windows de 64 bits.

INSTALAÇÃO

1. Extraia o conteúdo do ZIP para uma pasta nova. Mantenha o executável
   e os restantes ficheiros na mesma pasta.
2. Instale Python 3.12 x64 e Microsoft Visual C++ Redistributable x64.
3. Com acesso à Internet, execute Instalar_FootingsEC7_Windows.bat.
4. Abra FootingsEC7.exe para editar o projeto e importar reações.
5. Para calcular o estudo integrado, feche o programa e execute
   Instalar_OpenSeesPy_Windows.bat. Leia os termos do motor e prossiga
   apenas se os aceitar. Volte a abrir o programa.

PRIMEIRO CÁLCULO

Em Ficheiro > Estudo integrado R03C, escolha os ficheiros da pasta examples.

  Projeto JSON              synthetic-project.json
  Configuração R03C JSON    synthetic-settings.json

Selecione a pasta onde pretende criar o estudo. Mantenha o nome proposto
para a nova subpasta. Clique em Calcular e exportar. Na Síntese HTML,
confirme a pressão máxima CAR da sapata P, aproximadamente 72,52 kPa.

O exemplo ilustra o procedimento. Defina os parâmetros de cada obra com
base nos respetivos elementos de projeto e na caracterização do terreno.

CONSULTA E AJUDA

Consulte MANUAL_R03C.md para interpretar as unidades, as combinações,
os mapas de cálculo e as limitações das verificações. Se o motor não
arrancar, execute Diagnosticar_OpenSeesPy_Windows.bat.

A triagem de armaduras exige revisão pelo projetista. Verifique em separado
as amarrações, sobreposições, arranques e compatibilidade entre armaduras.
A pressão admissível por si só não demonstra a abordagem de cálculo DA1.
