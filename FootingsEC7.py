# -*- coding: utf-8 -*-
"""FootingsEC7 — ponto de entrada. Os módulos estão em footingsec7/."""
from footingsec7.cli import main, _write_fatal_error_log
from footingsec7.data import APP_NAME, VERSION, CalculationError, tk, messagebox
import sys

if __name__ == '__main__':
    from multiprocessing import freeze_support
    freeze_support()
    try:
        if len(sys.argv)==3 and sys.argv[1]=='--runtime-smoke':
            from footingsec7.runtime_smoke import run_runtime_smoke
            raise SystemExit(run_runtime_smoke(sys.argv[2]))
        raise SystemExit(main())
    except CalculationError as exc:
        print(f'Erro: {exc}', file=sys.stderr)
        raise SystemExit(2)
    except SystemExit:
        raise
    except Exception as exc:
        log_path = _write_fatal_error_log(exc)
        message = f'O programa encontrou um erro fatal.\n\n{exc}\n\nRegisto: {log_path}'
        print(message, file=sys.stderr)
        try:
            if tk is not None:
                root = tk.Tk();root.withdraw()
                messagebox.showerror(APP_NAME,message)
                root.destroy()
        except Exception:
            pass
        raise SystemExit(1)
