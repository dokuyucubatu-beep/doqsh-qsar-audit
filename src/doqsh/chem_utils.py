"""Shared RDKit SMILES parsing and thread-safe RDKit log suppression."""
from contextlib import contextmanager
import threading

from rdkit import Chem, RDLogger, rdBase

_RDKIT_LOG_LOCK = threading.Lock()
_RDKIT_LOG_DEPTH = 0
_SAVED_LOG_STATUS = None


def _snapshot_log_status():
    """Return {channel: enabled} parsed from rdBase.LogStatus()."""
    status = {}
    for line in rdBase.LogStatus().splitlines():
        if ":" not in line:
            continue
        channel, state = line.split(":", 1)
        channel, state = channel.strip(), state.strip()
        if channel and state in ("enabled", "disabled"):
            status[channel] = state == "enabled"
    return status


def _restore_log_status(status):
    """Restore each RDKit log channel to its recorded enabled/disabled state."""
    for channel, enabled in status.items():
        if enabled:
            RDLogger.EnableLog(channel)
        else:
            RDLogger.DisableLog(channel)


@contextmanager
def suppress_rdkit_logs():
    """Silence RDKit stderr log noise while the block runs.

    Reference-counted and lock-protected so nested or concurrent callers do not
    restore RDKit logging early, and the outermost exit restores every channel
    to its exact prior enabled/disabled state.
    """
    global _RDKIT_LOG_DEPTH, _SAVED_LOG_STATUS
    with _RDKIT_LOG_LOCK:
        if _RDKIT_LOG_DEPTH == 0:
            saved = _snapshot_log_status()
            RDLogger.DisableLog("rdApp.*")
            _SAVED_LOG_STATUS = saved
        _RDKIT_LOG_DEPTH += 1
    try:
        yield
    finally:
        with _RDKIT_LOG_LOCK:
            _RDKIT_LOG_DEPTH -= 1
            if _RDKIT_LOG_DEPTH == 0:
                saved = _SAVED_LOG_STATUS
                _SAVED_LOG_STATUS = None
                if saved is not None:
                    _restore_log_status(saved)


def parse_smiles(text):
    """Parse a SMILES string with RDKit while suppressing RDKit's stderr log noise.

    Returns an RDKit Mol with at least one atom, or None if text is not a string,
    is blank, or cannot be parsed by RDKit.
    """
    if not isinstance(text, str):
        return None
    s = text.strip()
    if not s:
        return None
    with suppress_rdkit_logs():
        mol = Chem.MolFromSmiles(s)
    if mol is None or not mol.GetNumAtoms():
        return None
    return mol
