# FootingsEC7 — OpenSeesPy 3D e OpsVis

## 1. Instalação

Consultar o procedimento do [README](../README.md); instalar adicionalmente `requirements-viewer-optional.txt` para o OpsVis.

**Bibliografia:** OpsVis: https://opsvis.readthedocs.io/en/latest/ ;
Kokot, *Opsvis: pre-, post-processing and visualization Python module for
OpenSeesPy*, SoftwareX 34 (2026) 102615,
https://doi.org/10.1016/j.softx.2026.102615.

## 2. Executar um caso real no programa

1. Calcular um conjunto sapata + viga + sapata com motor `experimental_3d_friction` ou `experimental_3d` e os dados geotécnicos necessários.
2. Na aba **OpenSeesPy 3D**, escolher uma combinação com estado `EXECUTADO — VERIFICAR`.
3. Na caixa **Pós-processamento**, selecionar **OpsVis**.
4. Clicar **Processar no OpsVis**. O programa reabre os dados do cálculo, reexecuta **apenas a combinação selecionada** e gera as figuras antes de eliminar o domínio OpenSees. Isto evita confundir casos sucessivos num motor global de estado mutável.
5. Em **Vista**, escolher Modelo, Deformada, N, Vy, Vz, T, My ou Mz.
6. Se o OpsVis rejeitar um elemento (modelo misto cascas/contacto/beam), ver o aviso no rodapé. A GUI NÃO substitui esse resultado por um gráfico falsificado. Usar o modo FootingsEC7 ou exportar VTK para inspeção complementar.

## 3. O que cada motor representa

| Motor | Vista | Fonte do resultado |
|---|---|---|
| FootingsEC7 | Geometria e malha XY | Implantação original auditada |
| FootingsEC7 | Pressões do contacto (kPa) | Molas/contacto calculados pelo OpenSeesPy |
| FootingsEC7 | Assentamentos (mm) | Deslocamentos nodais OpenSeesPy, não os assentamentos finais EC7 |
| FootingsEC7 | Esforços extremos N/Vy/Vz/T/My/Mz | `eleResponse(...,'localForce')` nos extremos de elementos |
| OpsVis | Modelo 3D | `opsvis.plot_model` com domínio OpenSees vivo |
| OpsVis | Deformada | `opsvis.plot_defo` com domínio OpenSees vivo |
| OpsVis | Diagramas N/Vy/Vz/T/My/Mz | `opsvis.section_force_diagram_3d` com domínio vivo, se suportado |

O OpsVis é uma biblioteca Python de pós-processamento e usa Matplotlib como backend. Os gráficos não são uma validação independente dos cálculos. Para imagens com tensões de contacto do solo, fronteiras de contacto, campos por nó/elemento e comparação 3D, o VTK/ParaView continua apropriado.

## 4. Precauções

- O botão OpsVis não efetua automaticamente GEO, STR, SLS nem aprovação EC2/EC7.
- As deformadas podem ser amplificadas automaticamente pelo OpsVis; consultar os deslocamentos numéricos em mm separadamente.
- Ações e sinais dos esforços são os do OpenSeesPy no referencial local; auditar eixos antes de pormenorizar.
- Os elementos zeroLengthContactASDimplex, ShellMITC4 e a viga elasticBeamColumn coexistem no domínio; a versão de OpsVis instalada pode não representar todas as famílias de elementos.
- A licença do OpsVis é GPLv3+. Para distribuição da ferramenta, avaliar o cumprimento das obrigações aplicáveis. Esta versão permanece em desenvolvimento.
- **Validação pendente:** testar `opsvis` REAL sobre um modelo misto 3D executado, sem módulos simulados. A bateria automatizada atual valida a ponte e as salvaguardas, não garante que todas as oito vistas sejam aceites pelo OpsVis.
