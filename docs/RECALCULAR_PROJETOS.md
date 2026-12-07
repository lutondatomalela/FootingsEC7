# Recálculo de projetos existentes — FootingsEC7

## 1. Preparação

Guarde o JSON original e uma cópia dos relatórios já emitidos. Não abra/salve o original sobre ele próprio. Execute `Auditar_Projeto_Antes_Recalculo_Windows.bat` sobre o ficheiro original e preserve o relatório e a cópia de segurança, identificados com SHA-256.

## 2. Dados de entrada a confirmar

- Sistema de coordenadas e unidade do ficheiro: **m** para coordenadas, **kN** para forças nodais, **kN·m** para momentos; **kN/m** e **kN·m/m** para reações lineares.
- Sinal de FZ, Hx/Hy e Mx/My/Mz do modelo global; origem física dos momentos e existência de excentricidades já incorporadas.
- Separação das combinações DA1-C1 (A1+M1+R1) e DA1-C2 (A2+M2+R1), e identificação das combinações ELS características, frequentes e quase permanentes, conforme aplicáveis.
- Dados geotécnicos e a respetiva fonte; nível freático, interface de contacto, deformabilidade e limites de assentamento. Uma `σadm` isolada não demonstra GEO/ELS.
- Posições reais das paredes/pilares, excentricidades e correspondência entre os IDs importados e a geometria resistente.

## 3. Recálculo e confrontação

Calcule um elemento de cada tipologia antes do lote completo. No relatório HTML da sapata isolada compare `q média comprimida = V/Acontacto` com `qmax` e `ex = My/V`, `ey = Mx/V`. Verifique o estado de **Auditoria numérica V2** na memória XLSX. Bloqueios e avisos são relevantes mesmo quando uma resistência isolada apresenta utilização inferior a 1.

A auditoria prévia e a auditoria numérica V2 identificam *condições necessárias*, não asseguram conformidade normativa nem compatibilidade com a estrutura global.

## 4. Ficheiros para comparação

Conserve e partilhe: JSON recalculado, ZIP de resultados (PDF/HTML/XLSX), `00_AUDITORIA_ENTRADA.md` e, se existir, a informação geotécnica e de combinações. Identifique pelo menos três resultados que parecem errados, com **fundação, combinação, grandeza e valor**; isso permite reproduzir o percurso do cálculo e distinguir erro de entrada, modelação e pós-processamento.
