#!/usr/bin/env python3
"""Audita ficheiros JSON antes do recálculo; não altera o projeto."""
import argparse
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from footingsec7.recalculation_audit import write_audit_files


def main(argv=None):
    p = argparse.ArgumentParser(description='FootingsEC7: auditoria não destrutiva de projeto.')
    p.add_argument('project', help='JSON original do projeto')
    p.add_argument('--out', help='Pasta de resultados; por omissão ao lado do JSON')
    p.add_argument('--backup', action='store_true', help='Cria cópia de segurança com SHA-256 verificado')
    args = p.parse_args(argv)
    source = Path(args.project).resolve()
    out = Path(args.out) if args.out else source.with_name(source.stem+'_AUDITORIA_V2')
    try:
        report, artifacts = write_audit_files(source, out, copy_input=args.backup)
    except (OSError, ValueError, TypeError, KeyError) as exc:
        print(f'ERRO DE AUDITORIA: {exc}', file=sys.stderr)
        return 2
    print(f"Estado: {report['status']}")
    print(f"{report['summary']['foundation_count']} fundações; "
          f"{report['summary']['blockers']} impedimentos e {report['summary']['warnings']} avisos")
    for f in artifacts:
        print('Gerado:', f)
    return 2 if report['summary']['blockers'] else 0


if __name__ == '__main__':
    raise SystemExit(main())
