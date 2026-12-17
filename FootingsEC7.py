# -*- coding: utf-8 -*-
"""FootingsEC7 — ponto de entrada. Os módulos estão em footingsec7/."""
from footingsec7.opensees_runtime import prepare_external_engine
# Optional engine: the base application must open even before installation.
prepare_external_engine(required=False)
from footingsec7.cli import main, _write_fatal_error_log
from footingsec7.data import APP_NAME, VERSION, CalculationError, tk, messagebox
import sys

if __name__ == '__main__':
    from multiprocessing import freeze_support
    freeze_support()
    if len(sys.argv)==2 and sys.argv[1]=='--r03c-gui':
        from footingsec7.r03c_gui import main as gui_main
        raise SystemExit(gui_main())
    if len(sys.argv)>1 and sys.argv[1]=='--r03c-study':
        from footingsec7.r03c_study import main as study_main
        try:
            raise SystemExit(study_main(sys.argv[2:]))
        except Exception as exc:
            print(f'Erro R03C: {exc}', file=sys.stderr)
            raise SystemExit(2)
    try:
        if len(sys.argv)==3 and sys.argv[1] in ('--runtime-smoke', '--runtime-smoke-no-engine'):
            from footingsec7.runtime_smoke import run_runtime_smoke
            raise SystemExit(run_runtime_smoke(sys.argv[2], require_engine=sys.argv[1]=='--runtime-smoke'))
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
