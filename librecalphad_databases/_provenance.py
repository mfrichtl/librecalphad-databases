"""Record logical source names even when tools and databases are installed apart."""

from hashlib import sha256
from importlib.util import find_spec
from pathlib import Path


def implementation_hashes(*modules: str) -> dict[str, str]:
    hashes = {}
    for name in modules:
        spec = find_spec(name)
        if spec is None or spec.origin is None:
            raise RuntimeError(f"Cannot locate the implementation source of {name}.")
        key = name.replace(".", "/") + ".py"
        hashes[key] = sha256(Path(spec.origin).read_bytes()).hexdigest()
    return hashes
