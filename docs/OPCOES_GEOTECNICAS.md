# FootingsEC7 V2.0.1 — Métodos de cálculo geotécnico

## Seleção na interface

**1. Analítico — parâmetros do terreno (EC7)**

Utiliza as propriedades características e condições geométricas e hidráulicas declaradas. O programa calcula a resistência ao carregamento e ao deslizamento segundo as hipóteses e limitações indicadas nas saídas. As verificações ELS dependem também de parâmetros de deformabilidade e da documentação geotécnica.

**2. Tensão limite — valor fornecido**

Escolher **exatamente um** dos submodos:

- **Tensão admissível (ELS), σadm, em kPa.** Indicar se a pressão é bruta ou líquida, a fonte do valor (recomendada, não condiciona a comparação numérica) e, no caso líquido, a tensão inicial σv0 na base. A comparação usa as pressões de contacto correspondentes às ações de serviço. **Não comprova GEO/ELU**, deslizamento ou assentamentos.
- **Resistência de cálculo (ELU), qRd, em kPa.** Indicar a referência do estudo e o âmbito para `DA1-C1`, `DA1-C2` ou ambos. O valor deve estar fundamentado para a **pressão efetiva** correspondente à área efetiva, à inclinação/resultante de cargas, à estratigrafia e ao nível freático. A rotina calcula, por combinação, `B' = B - 2|ex|`, `L' = L - 2|ey|`, `A'=B'L'` e `qEd=Vd,efetiva/A'`, comparando `qEd` com `qRd`. Um critério favorável é **parcial e condicionado**; o programa conserva um bloqueio de qualificação GEO integral. **Não comprova ELS**.

## Princípio de segurança

**Não existe conversão automática σadm → qRd ou qRd → σadm.** O fator `1,5 × σadm` da versão antiga foi removido da interface, do cálculo e das exportações novas. As opções legadas são aceites apenas para leitura dos ficheiros antigos e não produzem verificações.

| Resultado interno | Significado no relatório de projeto |
|---|---|
| `OK` | Verifica o **critério indicado** nas hipóteses válidas; não implica aprovação global |
| `NÃO OK` | Não verifica o critério analisado |
| `VERIFICAR` | Não demonstrado; faltam dados, elegibilidade, validade geométrica ou análise independente |

## Abrir projetos anteriores

- O modo `sigma_adm` legado é reconhecido como **Tensão limite — ELS**.
- Projetos antigos que tinham ativa a opção de conversão ELU são abertos com essa opção desativada e uma nota de migração. Os resultados antigos não devem ser reutilizados sem recálculo.
- Antes do recálculo do projeto EXEMPLO, guardar uma cópia do JSON e confirmar combinações C1/C2, tensão fornecida e fundamentação.

## Limitações da versão

A análise estrutural OpenSeesPy, o modelo de contacto e as verificações EC2 permanecem separados do método geotécnico escolhido. O coeficiente de reação `ks` não é determinado a partir de σadm nem de qRd. A prova integral GEO, os assentamentos de longo prazo, as regiões D e a resistência das ligações carecem das evidências e dos modelos físicos identificados nos relatórios. A aprovação de testes de software não equivale à validação integral da fundação.

**Referências:** NP EN 1997-1:2010, §§2.4, 6.5 e 6.6, incluindo o Anexo Nacional; NP EN 1992-1-1:2010 e emenda A1:2019 para as verificações estruturais.
