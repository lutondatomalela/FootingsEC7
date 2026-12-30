# Changelog

## 3.5.0 — Editor, resultados e ligações oblíquas

- A triagem da amarração reta nas ligações de duas sapatas considera o recobrimento perpendicular a cada face, incluindo quando muda o bordo condicionante. Reveja as ligações oblíquas avaliadas anteriormente.
- A disponibilidade geométrica ao longo do eixo não comprova a amarração de cada varão.
- O editor pede confirmação antes de descartar alterações e conserva os dados se a gravação falhar.
- A importação de reações reduz a memória utilizada e evita uma segunda leitura de folhas Excel sem dimensões declaradas no formato suportado.
- A síntese de vigas distingue resultados incompletos, critérios excedidos e pesquisa sem seleção.
- Os relatórios identificam a origem dos picos locais e conservam o sinal dos esforços. A tabela de picos serve para diagnóstico.
- A verificação da capacidade de carga não drenada interrompe o cálculo fora do domínio da expressão de inclinação.

## 3.1.0 — Triagem de vigas de equilíbrio

- Consulta da triagem de vigas e das alternativas rejeitadas na janela de resultados.
- Validação de casos com e sem solução a partir do pacote Windows extraído.

- Configuração da triagem de vigas de equilíbrio por seleção individual ou múltipla.
- Pesquisa opcional de armaduras em duas camadas, terceiro ramo interior e verificação biaxial por amostragem.
- Registo das tentativas, critérios condicionantes e limitações nas tabelas HTML e XLSX.
- Reutilização dos termos de integração independentes das áreas de armadura.
- As verificações das vigas permanecem preliminares. A pormenorização executiva exige revisão pelo projetista.

## 3.0.2 — Desempenho e consulta de resultados

- Comparação de malhas e seleção do número de processos por malha.
- Consulta das verificações longitudinais por região e dos esforços concomitantes.
- Identificação da faixa, do lado do corte e do acréscimo de momento na folha Verificações e na síntese HTML.
- Verificação de coerência das versões antes de gerar o pacote Windows.

## 3.0.1 — Relatórios R03C

- PDF, Excel e HTML identificam o caso, a variante e a malha de cada máximo por fundação, com o limite adotado e a utilização.
- Excel com larguras ajustadas, filtros e cabeçalhos de alto contraste. O HTML mantém o cabeçalho visível durante a leitura.
- A consulta de mapas e a memória PDF rejeitam campos incompletos ou inconsistentes.
- A pasta final só é criada após a exportação dos ficheiros. Uma falha permite repetir a exportação para o mesmo destino.
- Mantêm-se o cálculo R03C e as exclusões da versão 3.0.0.

## 3.0.0 — R03C
- Núcleo de análise baseado na metodologia R03C I: malha conformante, placas de espessura variável, contacto unilateral, interfaces distribuídas e recuperação nativa.
- Triagem N–M, tensões e fendilhação, corte B e diagnósticos simplificados locais. Seleção de candidatos longitudinais em malhas comuns.
- Configuração por formulário e editor estruturado; consulta de mapas e resultados.
- Memória de cálculo de estudo, XLSX/HTML/JSON, armaduras e medições geométricas.
- Lançador Windows x64 e instalação separada do OpenSeesPy.
- Âmbito explícito: sem aprovação global EC2/EC7, sem dimensionamento resistente das vigas, amarrações, arranques ou compatibilidade executiva integral. Mantida a análise histórica como percurso separado.
