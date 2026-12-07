FootingsEC7 v2.2.1-candidate — Windows x64
Distribuicao publica com dependencias instaladas pelo utilizador

1. Extrair todo o ZIP para uma pasta com permissao de escrita.
2. Instalar Python 3.12 x64 e Microsoft Visual C++ Redistributable x64
   (se ainda nao instalados) a partir das paginas oficiais:
   https://www.python.org/downloads/windows/
   https://learn.microsoft.com/cpp/windows/latest-supported-vc-redist
3. Executar Instalar_FootingsEC7_Windows.bat uma vez.
4. Para analise MEF 3D, executar Instalar_OpenSeesPy_Windows.bat,
   consultar os termos e aceitar apenas se aplicaveis ao seu uso.
5. Abrir FootingsEC7.exe. O lancador abre a aplicacao Python original,
   com a mesma interface e motor de calculo. Conservar toda a pasta.

O ficheiro EXE e um lancador nativo .NET Framework para Windows x64,
nao uma aplicacao Python autonomamente congelada. O ZIP nao redistribui
Python, as wheels, as DLL de terceiros ou o motor OpenSeesPy.
O ambiente .venv e criado localmente, com pacotes oficiais do PyPI,
versoes exatas e hashes SHA-256. A primeira instalacao necessita de Internet.
Os usos analiticos nao necessitam do motor OpenSeesPy.

Licencas das dependencias: os pacotes instalados pelo utilizador
conservam as suas proprias licencas e metadados. O licenciamento do
OpenSeesPy deve ser respeitado. Ver:
https://openseespydoc.readthedocs.io/en/latest/
https://opensees.github.io/OpenSeesDocumentation/developer/license.html
Shapely e GEOS: https://shapely.readthedocs.io/ e https://libgeos.org/
NumPy e SciPy: https://numpy.org/ e https://scipy.org/
ReportLab: https://pypi.org/project/reportlab/
openpyxl: https://pypi.org/project/openpyxl/
Pillow: https://pypi.org/project/pillow/

A compilacao PyInstaller para utilizacao privada continua disponivel
no repositorio. Nao redistribuir o pacote autonomo sem cumprir as
licencas de todas as dependencias.

Pre-release de desenvolvimento. Nao constitui certificacao EC2/EC7.
Consultar FECHO_RELEASE.md e validar cada projeto pelo engenheiro.
