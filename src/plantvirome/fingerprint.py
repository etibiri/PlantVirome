"""File identity helpers; fast metadata is not a content checksum."""
import hashlib
import json
from pathlib import Path


def canonical_digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, ensure_ascii=False,
                                     separators=(',', ':'), allow_nan=False).encode()).hexdigest()


def fingerprint(path, mode='fast'):
    if mode not in {'none', 'fast', 'sha256'}:
        raise ValueError(f'Unknown fingerprint mode: {mode}')
    p = Path(path)
    row = {'path': str(p.absolute()), 'mode': mode}
    try:
        row['resolved_path'] = str(p.resolve())
        st = p.stat()
        if not p.is_file():
            return dict(row, state='not_regular_file')
        row['state'] = 'present'
        if mode == 'none':
            return row
        row.update(size_bytes=st.st_size, mtime_ns=st.st_mtime_ns)
        if mode == 'sha256':
            digest = hashlib.sha256()
            with p.open('rb') as f:
                for block in iter(lambda: f.read(1024 * 1024), b''):
                    digest.update(block)
            after = p.stat()
            if (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns) != (
                    after.st_dev, after.st_ino, after.st_size, after.st_mtime_ns, after.st_ctime_ns):
                return dict(row, state='changed_during_hash')
            row['sha256'] = digest.hexdigest()
    except FileNotFoundError:
        row['state'] = 'missing'
    except (OSError, RuntimeError) as exc:
        row.update(state='unreadable', error_type=type(exc).__name__)
    return row


def inventory(path, mode='fast'):
    """Inventory directory files without following directory symlinks."""
    p = Path(path)
    if not p.is_dir():
        return [fingerprint(p, mode)]
    rows = []
    import os
    def onerror(exc):
        rows.append({'path': str(exc.filename), 'state': 'unreadable', 'mode': mode})
    for root, dirs, files in os.walk(p, followlinks=False, onerror=onerror):
        for d in list(dirs):
            if (Path(root) / d).is_symlink():
                rows.append({'path': str((Path(root)/d).absolute()), 'state': 'directory_symlink_not_traversed', 'mode': mode})
                dirs.remove(d)
        dirs.sort()
        for name in sorted(files):
            rows.append(fingerprint(Path(root)/name, mode))
    return rows or [{'path': str(p.absolute()), 'state': 'empty_directory', 'mode': mode}]
