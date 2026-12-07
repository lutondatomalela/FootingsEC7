# Estado de qualificação — v2.2.1-candidate

Distribuição candidata para ensaios, sem aprovação integral EC2/EC7. Motor numérico e guardas de validação preservados. Os testes de regressão são sintéticos; não incluem os projetos privados.

| Área | Condição de fecho | Estado |
|---|---|---|
| Convergência física | Duas transições estáveis, com qualificação dos cortes | Pendente |
| EC2 | Flexão, corte, punçoamento, regiões D, fendilhação, amarrações e pormenorização | Parcial |
| EC7 | DA1, resistência ao carregamento, deslizamento, assentamentos e dados geotécnicos | Parcial |
| Compilação | Windows x64, execução do binário, ensaio de GUI e exportações | A confirmar em Windows |
| Publicação estável | Validação independente e direitos de distribuição | Pendente |

## Compilação Windows com motor externo

Python 3.12 x64, Microsoft Visual C++ Redistributable e ligação à Internet para instalação das dependências. Na raiz do código:

```powershell
py -3.12 -m venv .venv
powershell -ExecutionPolicy Bypass -File packaging/build_windows.ps1 -Python .venv\Scripts\python.exe
```

A distribuição *one-dir* contém `FootingsEC7.exe` e `_internal`, sem OpenSeesPy. A regressão é executada noutro ambiente, com motor real. O arquivo congelado é inspecionado e a compressão só é feita após dois smoke tests: sem motor (analítico, GUI, XLSX/PDF e bloqueio explícito de MEF) e após instalação privada das duas wheels oficiais do PyPI (benchmark de viga, rede 3D, GUI, XLSX/PDF). Não equivale à validação integral do programa.

Não redistribuir o executável com o motor OpenSeesPy sem verificar as condições de licença aplicáveis. Não incluir arquivos privados, relatórios de obras, dados de entrada de clientes nem cópias das normas.
