# FootingsEC7 v3.0.1 — Windows x64

## 3.0.1 — Relatórios R03C

- PDF, Excel e HTML identificam o caso, a variante e a malha de cada máximo por fundação, com o limite adotado e a utilização.
- Excel com larguras ajustadas, filtros e cabeçalhos de alto contraste. O HTML mantém o cabeçalho visível durante a leitura.
- A consulta de mapas e a memória PDF rejeitam campos incompletos ou inconsistentes.
- A pasta final só é criada após a exportação dos ficheiros. Uma falha permite repetir a exportação para o mesmo destino.
- Mantêm-se o cálculo R03C e as exclusões da versão 3.0.0.

Inclui executável com ícone, código-fonte, instaladores, documentação, exemplo sintético, mapas e relatórios PDF/HTML/XLSX/JSON. O lançador requer Python 3.12 x64 e OpenSeesPy instalado separadamente. Extrair todo o ZIP antes da instalação.

Esta versão não certifica o dimensionamento de um projeto. Punçoamento e regiões D são diagnósticos simplificados; amarrações, sobreposições, arranques, compatibilidade executiva integral, caracterização geotécnica e resistência das vigas ficam fora do âmbito R03C. A verificação de DA1 e do terreno depende dos dados e validação independente do projetista.

Consulte MANUAL_R03C.md e SHA256SUMS.txt. Não inclui dados de obra nem bibliotecas nativas de terceiros.
