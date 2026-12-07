FootingsEC7 v2.2.1-candidate — Windows x64, motor externo

1. Extrair todo o ZIP. Manter _internal junto de FootingsEC7.exe.
2. Abrir FootingsEC7.exe. As funções analíticas podem ser usadas sem OpenSeesPy.
3. Para MEF 3D: instalar Python 3.12 x64 (https://www.python.org/downloads/windows/)
   e Microsoft Visual C++ Redistributable x64.
4. Executar Instalar_OpenSeesPy_Windows.bat, ler os termos e confirmar se aplicáveis.
   O instalador obtém exclusivamente as duas wheels oficiais 3.8.0.0, com SHA-256 fixado.
   Motor instalado em %LOCALAPPDATA%\FootingsEC7\engine\3.8.0.0.
5. Fechar e reabrir FootingsEC7.exe. Sem motor válido, a análise 3D é bloqueada.

Diagnóstico: FootingsEC7.exe --runtime-smoke "%TEMP%\FootingsEC7-smoke.json"
O ZIP não contém OpenSeesPy nem as suas DLL/PYD. A instalação separada não concede
direitos de utilização comercial ou redistribuição; cumprir os termos dos titulares.
https://openseespydoc.readthedocs.io/en/latest/
https://opensees.github.io/OpenSeesDocumentation/developer/license.html

Pré-release de desenvolvimento. Não é uma certificação EC2/EC7.
