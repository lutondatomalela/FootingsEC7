"""Sincronização e carregamento auditável do OpenSeesPy.

A versão Windows contém extensões nativas; ter o pacote instalado não é
suficiente se o executável Python ou alguma DLL for incompatível. Nunca
mascarar uma falha de importação como sucesso da análise estrutural.
"""
from __future__ import annotations
import importlib
import platform
import sys
import threading

OPENSEES_LOCK = threading.RLock()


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
            '3. Abrir depois com Iniciar_FootingsEC7_Windows.bat.\n'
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
        return importlib.import_module('openseespy.opensees')
    except (ImportError, OSError, RuntimeError) as exc:
        raise RuntimeError(runtime_guidance(exc)) from exc
