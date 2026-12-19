# FootingsEC7 v3.0.2 — Windows x64

## 3.0.2 — Desempenho e consulta de resultados

- O estudo R03C permite escolher entre um e quatro processos para analisar componentes independentes. A opção JSON conserva o valor da configuração. O ganho depende do modelo e da memória disponível.
- **Comparar malhas** apresenta indicadores geométricos sem alterar a configuração. Esta comparação não demonstra a convergência dos esforços.
- Em **Resultados → Verificações**, selecione uma região para consultar as verificações longitudinais por ordem decrescente de utilização. A mesma linha identifica os esforços concomitantes, a variante, a malha e a secção.
- Excel e HTML apresentam a faixa, o lado do corte, o momento inicial e o acréscimo associado ao esforço transverso. Recalcule os estudos anteriores para obter estes campos.

Extraia a distribuição para uma pasta nova. Mantenha os ficheiros das versões anteriores nas respetivas pastas.

Inclui executável com ícone, código-fonte, instaladores, documentação, exemplo sintético, mapas e relatórios PDF/HTML/XLSX/JSON. O lançador requer Python 3.12 x64 e OpenSeesPy instalado separadamente. Extrair todo o ZIP antes da instalação.

Esta versão não certifica o dimensionamento de um projeto. Punçoamento e regiões D são diagnósticos simplificados; amarrações, sobreposições, arranques, compatibilidade executiva integral, caracterização geotécnica e resistência das vigas ficam fora do âmbito R03C. A verificação de DA1 e do terreno depende dos dados e validação independente do projetista.

Consulte MANUAL_R03C.md e SHA256SUMS.txt. Não inclui dados de obra nem bibliotecas nativas de terceiros.
