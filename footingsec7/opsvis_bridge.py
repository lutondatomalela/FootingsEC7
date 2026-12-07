"""Pós-processamento *opcional* de UM caso num domínio OpenSeesPy ativo.

Não recria nem inventa deslocamentos ou forças a partir de tabelas. O callback
é executado pelo motor ANTES de ops.wipe(); nunca por cima de uma análise
subsequente, dado que o domínio OpenSeesPy é global ao processo.

O OpsVis usa Matplotlib. É uma ferramenta de visualização, não um solver novo.
O suporte aos elementos mistos ShellMITC4/zeroLengthContactASDimplex é
verificado em tempo de execução e cada gráfico falhado fica diagnosticado.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any
import re

VIEWS: tuple[tuple[str, str], ...] = (
    ('Modelo', 'model'), ('Deformada', 'defo'),
    ('N', 'N'), ('Vy', 'Vy'), ('Vz', 'Vz'),
    ('T', 'T'), ('My', 'My'), ('Mz', 'Mz'),
)


def safe_case_name(case: str, combination: str) -> str:
    """Nome de ficheiro sem delimitadores perigosos para os snapshots."""
    key = re.sub(r'[^A-Za-z0-9_-]+', '_', f'{case}_{combination}')
    return key.strip('_')[:90] or 'case'


@dataclass
class OpsvisCapture:
    """Resultado reprodutível do pós-processamento de uma única combinação.

    A execução numérica e as verificações continuam a cargo do FootingsEC7;
    estes PNG são apenas visualizações auxiliares.
    """
    destination: Path
    case: str
    combination: str
    paths: dict[str, Path] = field(default_factory=dict)
    errors: dict[str, str] = field(default_factory=dict)
    called: bool = False

    def __post_init__(self):
        self.destination = Path(self.destination)

    def __call__(self, ops: Any) -> None:
        """Captura a partir do domínio vivo OpenSees, enquanto bloqueado."""
        if self.called:
            raise RuntimeError('OpsVis: não reutilizar o mesmo coletor em vários casos.')
        self.called = True
        try:
            import opsvis as opsv
            import matplotlib.pyplot as plt
        except (ImportError, OSError) as exc:
            self.errors['Dependências'] = (
                'OpsVis indisponível: instale requirements-viewer-optional.txt '
                f'e requirements-opensees-optional.txt ({exc}).'
            )
            return

        self.destination.mkdir(parents=True, exist_ok=True)
        name = safe_case_name(self.case, self.combination)
        for title, operation in VIEWS:
            fig = None
            try:
                fig = plt.figure(figsize=(9.0, 6.5), dpi=115)
                ax = fig.add_subplot(111, projection='3d')
                if operation == 'model':
                    opsv.plot_model(node_labels=0, element_labels=0,
                                    node_supports=False, local_axes=False,
                                    gauss_points=False, ax=ax)
                elif operation == 'defo':
                    opsv.plot_defo(interpFlag=0, node_supports=False, ax=ax)
                else:
                    # Exige elemento de viga 3D suportado pelo OpsVis. O modelo
                    # também contém cascas e contacto: falhas são explícitas.
                    opsv.section_force_diagram_3d(operation, sfac=0.01,
                                                   node_supports=False, ax=ax)
                ax.set_title(f'{self.case}/{self.combination} | OpsVis · {title}\n'
                             'Modelo MEF experimental, NÃO é verificação EC2/EC7', fontsize=10)
                path = self.destination / f'{name}_opsvis_{operation}.png'
                fig.savefig(path, dpi=135, bbox_inches='tight')
                if not path.exists() or path.stat().st_size == 0:
                    raise OSError('O gráfico resultou num ficheiro vazio.')
                self.paths[title] = path
            except Exception as exc:
                self.errors[title] = f'{type(exc).__name__}: {exc}'
            finally:
                if fig is not None:
                    plt.close(fig)
