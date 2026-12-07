# Estado de qualificação — v2.2.1-candidate

Distribuição candidata para ensaios, sem aprovação integral EC2/EC7. Motor numérico e guardas de validação preservados. Os testes de regressão são sintéticos; não incluem os projetos privados.

| Área | Condição de fecho | Estado |
|---|---|---|
| Convergência física | Duas transições estáveis, com qualificação dos cortes | Pendente |
| EC2 | Flexão, corte, punçoamento, regiões D, fendilhação, amarrações e pormenorização | Parcial |
| EC7 | DA1, resistência ao carregamento, deslizamento, assentamentos e dados geotécnicos | Parcial |
| Compilação | Windows x64, execução do binário, ensaio de GUI e exportações | A confirmar em Windows |
| Publicação estável | Validação independente e direitos de distribuição | Pendente |

## Compilação para utilização privada

Python 3.12 x64, Microsoft Visual C++ Redistributable e ligação à Internet para instalação das dependências. Na raiz do código:

```powershell
py -3.12 -m venv .venv
powershell -ExecutionPolicy Bypass -File packaging/build_windows.ps1 -Python .venv\Scripts\python.exe
```

A distribuição *one-dir* contém `FootingsEC7.exe` e `_internal`. A compressão só é feita após aprovação da regressão (salvo opção explícita de diagnóstico) e do smoke test do executável. Este smoke test inclui importação OpenSeesPy, benchmark de viga, recursos Tk e escrita XLSX/PDF. Não equivale à validação integral do programa.

Não redistribuir o executável com o motor OpenSeesPy sem verificar as condições de licença aplicáveis. Não incluir arquivos privados, relatórios de obras, dados de entrada de clientes nem cópias das normas.
