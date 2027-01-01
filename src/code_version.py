"""Which code produced a run: the commit, and a checksum of every project file the run loaded."""
import os
import sys
from pathlib import Path

from progress import file_sha256

SOURCE = Path(__file__).resolve().parent


def code_version():
    """Call it when the result is written, so that every module is already loaded."""
    loaded = {Path(module.__file__).resolve() for module in list(sys.modules.values()) if getattr(module, '__file__', None)}
    return dict(commit=os.environ.get('CODE_COMMIT') or 'unknown', committed=os.environ.get('CODE_COMMITTED') == '1',
                files={f'src/{path.name}': file_sha256(path) for path in sorted(loaded) if path.parent == SOURCE})
