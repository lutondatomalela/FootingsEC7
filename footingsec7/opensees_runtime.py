"""Sincronização e carregamento auditável do OpenSeesPy.

A versão Windows contém extensões nativas; ter o pacote instalado não é
suficiente se o executável Python ou alguma DLL for incompatível. Nunca
mascarar uma falha de importação como sucesso da análise estrutural.
"""
from __future__ import annotations
import importlib
import importlib.metadata
import os
import struct
from pathlib import Path
import platform
import sys
import threading

OPENSEES_LOCK = threading.RLock()
ENGINE_VERSION = '3.8.0.0'
_prepared_root = None
_dll_handles = []


def external_engine_dir():
    """Fixed per-user location; never search working directories or PATH."""
    base = os.environ.get('LOCALAPPDATA')
    if not base or not Path(base).is_absolute():
        raise RuntimeError('LOCALAPPDATA inválido; não é possível localizar o motor externo.')
    return Path(base) / 'FootingsEC7' / 'engine' / ENGINE_VERSION


def _validate_external_engine(root):
    root = Path(root)
    versions = {d.metadata['Name'].lower(): d.version for d in importlib.metadata.distributions(path=[str(root)]) if d.metadata['Name']}
    for name in ('openseespy', 'openseespywin'):
        if versions.get(name) != ENGINE_VERSION or not (root / name / '__init__.py').is_file():
            raise RuntimeError(f'{name} {ENGINE_VERSION} não instalado na pasta privada: {root}')
    if not any((root / 'openseespywin').rglob('*.pyd')):
        raise RuntimeError('Extensão nativa Windows do OpenSeesPy não encontrada.')
    return root.resolve()


def prepare_external_engine(required=True):
    """Use only the separately installed Windows wheel in the frozen app."""
    global _prepared_root
    if not (sys.platform == 'win32' and getattr(sys, 'frozen', False)):
        return None
    with OPENSEES_LOCK:
        if _prepared_root is not None:
            return _prepared_root
        try:
            if sys.version_info[:2] != (3, 12) or struct.calcsize('P') != 8:
                raise RuntimeError('Motor externo requer Python 3.12 x64.')
            root = _validate_external_engine(external_engine_dir())
            native = root / 'openseespywin'
            directories = {native, *(p.parent for p in native.rglob('*.dll')), *(p.parent for p in native.rglob('*.pyd'))}
            # Keep handles alive for the lifetime of the process (including spawn workers).
            _dll_handles.extend(os.add_dll_directory(str(p)) for p in sorted(directories))
            if str(root) not in sys.path:
                sys.path.append(str(root))
            importlib.invalidate_caches()
            _prepared_root = root
            return root
        except (OSError, RuntimeError, ValueError) as exc:
            if required:
                raise RuntimeError(str(exc)) from exc
            return None



def runtime_guidance(exc: BaseException) -> str:
    """Informação para diagnosticar o Python que corre realmente o FootingsEC7."""
    detail = str(exc).strip() or type(exc).__name__
    if len(detail) > 450:
        detail = detail[:450] + '…'
    message = (
        'O motor OpenSeesPy não pôde ser carregado. O cálculo 3D NÃO foi executado.\n'
        f'Python em utilização: {sys.executable}\n'
        f'Versão: {sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro}'
        f' ({platform.architecture()[0]})\n'
        f'Erro original: {detail}'
    )
    if sys.platform == 'win32':
        message += (
            '\n\nPara reparar sem alterar o Python do sistema:\n'
            '1. Guardar o projecto FootingsEC7.\n'
            '2. Executar Instalar_OpenSeesPy_Windows.bat, na pasta do programa.\n'
            '3. Fechar e voltar a abrir FootingsEC7.exe (ou o lançador do código-fonte).\n'
            '4. Se persistir o erro: verificar Microsoft Visual C++ '
            'Redistributable x64 e executar Diagnosticar_OpenSeesPy_Windows.bat.\n'
            'Configuração recomendada: Python 3.12 x64, '
            'openseespy/openseespywin 3.8.0.0.'
        )
    else:
        message += '\nVerificar a instalação nativa neste interpretador Python.'
    return message


def load_opensees():
    """Importar OpenSeesPy real; lançar mensagem útil também em RuntimeError."""
    try:
        root = prepare_external_engine()
        if root is not None:
            # Verify top-level origins before executing the wheel modules.
            for name in ('openseespy', 'openseespywin'):
                spec = importlib.util.find_spec(name)
                if spec is None or not spec.origin or not Path(spec.origin).resolve().is_relative_to(root):
                    raise RuntimeError(f'Origem inesperada do motor externo: {name}')
        ops = importlib.import_module('openseespy.opensees')
        if root is not None and not Path(ops.__file__).resolve().is_relative_to(root):
            raise RuntimeError('O OpenSeesPy carregado não pertence à instalação privada.')
        return ops
    except (ImportError, OSError, RuntimeError) as exc:
        raise RuntimeError(runtime_guidance(exc)) from exc
