"""Shared helpers for configuration, artifact paths and provenance.

Scripts under ``workflow/scripts/<area>/`` import this package after adding
``workflow/scripts`` to ``sys.path``::

    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from common import config, provenance
"""
