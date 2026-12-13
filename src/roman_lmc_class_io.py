"""Atomic files with readback for the external staging volume."""
import csv
import io
import json
import os
import tempfile
import time

import numpy as np


def save_bytes(path, payload):
    for retry in range(5):
        tmp=None
        try:
            with tempfile.NamedTemporaryFile(dir=path.parent,suffix='.part',delete=False) as f:
                tmp=f.name
                f.write(payload)
                f.flush()
                os.fsync(f.fileno())
            os.replace(tmp,path)
            tmp=None
            if path.read_bytes()!=payload:
                raise OSError('Incomplete readback '+path.name)
            return
        except OSError:
            if retry==4:
                raise
            time.sleep(.5*(retry+1))
        finally:
            if tmp and os.path.exists(tmp):
                os.unlink(tmp)


def numpy_json(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating):
        return float(value)
    if isinstance(value, np.bool_):
        return bool(value)
    raise TypeError(f'Unsupported JSON value {type(value).__name__}')


def write_json(path, data):
    save_bytes(path, (json.dumps(data, indent=2, default=numpy_json, allow_nan=False)+'\n').encode())


def csv_output(path,rows,*,fields):
    f=io.StringIO(newline='')
    writer=csv.DictWriter(f,fieldnames=fields)
    writer.writeheader()
    writer.writerows(rows)
    save_bytes(path,f.getvalue().encode())
