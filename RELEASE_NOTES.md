## FootingsEC7 3.5.0

Descarregue **FootingsEC7_v3.5.0_Windows_x64.zip** e extraia todo o conteúdo para uma pasta nova. Consulte o manual ilustrado em PDF para acompanhar o primeiro cálculo.

### Principais alterações

- O editor protege as alterações por guardar e conserva os dados se a gravação falhar.
- A importação de reações em Excel utiliza menos memória.
- O resumo das vigas distingue verificações excedidas, avaliações incompletas e pesquisas sem solução.
- Os relatórios permitem localizar os picos de esforços e identificar a combinação condicionante.
- A triagem da amarração reta nas ligações de duas sapatas considera o recobrimento perpendicular a cada face. **Reveja as ligações oblíquas avaliadas em versões anteriores.**

### Instalação

Windows x64, Python 3.12 x64 e Microsoft Visual C++ Redistributable x64. Execute `Instalar_FootingsEC7_Windows.bat`. Para o estudo integrado, instale o OpenSeesPy em separado através de `Instalar_OpenSeesPy_Windows.bat`, após consultar e aceitar os termos aplicáveis. Inicie o programa com `FootingsEC7.exe`.

### Âmbito

A triagem geométrica ao longo do eixo da viga não comprova a amarração individual dos varões. Verifique a pormenorização, as interfaces e as regiões de descontinuidade. Uma pressão admissível por si só não demonstra a resistência geotécnica em ELU nem a Abordagem de Cálculo 1. Consulte os limites de aplicação no manual.
