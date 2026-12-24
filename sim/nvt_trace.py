"""Convert DBC variable placements and access sequences into RTSim .nvt traces.

Address encoding matches RTSim's DRCDecoder (RTSim/Decoders/DRCDecoder/DRCDecoder.cpp)
under the repository's 1-channel, 1-rank, 1-bank, 1-subarray RTM configs:

    workingAddr = address >> log2(cacheline_size)          # default 64 B -> 6 bits
    domain      = workingAddr & (num_domains - 1)          # colBits = log2(DOMAINS)
    dbc         = (workingAddr >> log2(num_domains)) % num_dbcs

Therefore:
    address = (dbc_idx * num_domains + domain_offset) * cacheline_size

Trace header is ``NVMV0`` so NVMainTraceReader consumes the version line without
dropping the first memory access and parses 5-field trace lines:
    <cycle> <R|W> 0x<hex_address> <128-hex-char data> <thread_id>
"""

from collections.abc import Sequence
from pathlib import Path


CACHELINE_SIZE = 64
TRACE_HEADER = "NVMV0"
ZERO_DATA_BLOCK = "0" * 128
VALID_OPS = frozenset({"R", "W"})


def _is_power_of_two(n: int) -> bool:
    return n > 0 and (n & (n - 1)) == 0


def _validate_positive_int(name: str, value: int) -> None:
    if type(value) is not int or value <= 0:
        raise ValueError(f"{name} must be a positive integer")


def encode_address(
    dbc_idx: int,
    domain_offset: int,
    num_domains: int,
    *,
    cacheline_size: int = CACHELINE_SIZE,
) -> int:
    """Encode (dbc_idx, domain_offset) into a physical byte address for DRCDecoder."""
    if type(dbc_idx) is not int or dbc_idx < 0:
        raise ValueError(f"dbc_idx must be a nonnegative integer, got {dbc_idx!r}")
    _validate_positive_int("num_domains", num_domains)
    if not _is_power_of_two(num_domains):
        raise ValueError(f"num_domains must be a power of two for DRCDecoder, got {num_domains}")
    if type(domain_offset) is not int or not 0 <= domain_offset < num_domains:
        raise ValueError(
            f"domain_offset must be in [0, {num_domains}), got {domain_offset!r}"
        )
    _validate_positive_int("cacheline_size", cacheline_size)
    if not _is_power_of_two(cacheline_size):
        raise ValueError(
            f"cacheline_size must be a power of two, got {cacheline_size}"
        )
    return (dbc_idx * num_domains + domain_offset) * cacheline_size


def decode_address(
    address: int,
    num_dbcs: int,
    num_domains: int,
    *,
    cacheline_size: int = CACHELINE_SIZE,
) -> tuple[int, int]:
    """Decode a physical address back to (dbc_idx, domain_offset) as DRCDecoder does."""
    if type(address) is not int or address < 0:
        raise ValueError(f"address must be a nonnegative integer, got {address!r}")
    _validate_positive_int("num_dbcs", num_dbcs)
    _validate_positive_int("num_domains", num_domains)
    _validate_positive_int("cacheline_size", cacheline_size)
    if not _is_power_of_two(num_dbcs) or not _is_power_of_two(num_domains):
        raise ValueError("num_dbcs and num_domains must be powers of two")
    if not _is_power_of_two(cacheline_size):
        raise ValueError("cacheline_size must be a power of two")

    working = address // cacheline_size
    domain_offset = working % num_domains
    dbc_idx = (working // num_domains) % num_dbcs
    return dbc_idx, domain_offset


def build_address_map(
    dbcs: Sequence[Sequence[int | None]],
    num_domains: int,
    *,
    cacheline_size: int = CACHELINE_SIZE,
) -> dict[int, int]:
    """Map every placed variable index in ``dbcs`` to its physical RTSim address."""
    num_dbcs = len(dbcs)
    _validate_positive_int("num_dbcs", num_dbcs)
    _validate_positive_int("num_domains", num_domains)
    if not _is_power_of_two(num_dbcs):
        raise ValueError(f"num_dbcs must be a power of two for DRCDecoder, got {num_dbcs}")
    if not _is_power_of_two(num_domains):
        raise ValueError(f"num_domains must be a power of two for DRCDecoder, got {num_domains}")

    addr_map: dict[int, int] = {}
    for dbc_idx, dbc in enumerate(dbcs):
        if len(dbc) > num_domains:
            raise ValueError(
                f"DBC {dbc_idx} has {len(dbc)} entries, exceeding num_domains={num_domains}"
            )
        for offset, var_idx in enumerate(dbc):
            if var_idx is None:
                continue
            if type(var_idx) is not int or var_idx < 0:
                raise ValueError(f"Invalid variable index {var_idx!r} in DBC {dbc_idx}")
            if var_idx in addr_map:
                raise ValueError(f"Duplicate variable index {var_idx} in placement")
            addr_map[var_idx] = encode_address(
                dbc_idx, offset, num_domains, cacheline_size=cacheline_size
            )
    return addr_map


def generate_nvt_lines(
    dbcs: Sequence[Sequence[int | None]],
    seq: Sequence[int],
    num_domains: int,
    *,
    op: str | Sequence[str] = "R",
    cycle_start: int = 0,
    cycle_step: int = 1,
    thread_id: int = 0,
    cacheline_size: int = CACHELINE_SIZE,
) -> list[str]:
    """Generate RTSim NVMainTrace lines (including the NVMV0 header)."""
    if type(cycle_start) is not int or cycle_start < 0:
        raise ValueError("cycle_start must be a nonnegative integer")
    _validate_positive_int("cycle_step", cycle_step)
    if type(thread_id) is not int or thread_id < 0:
        raise ValueError("thread_id must be a nonnegative integer")

    addr_map = build_address_map(dbcs, num_domains, cacheline_size=cacheline_size)

    if isinstance(op, str):
        if op not in VALID_OPS:
            raise ValueError(f"Unsupported op {op!r}; expected one of {sorted(VALID_OPS)}")
        ops = [op] * len(seq)
    else:
        ops = list(op)
        if len(ops) != len(seq):
            raise ValueError(
                f"Length of ops ({len(ops)}) must match length of seq ({len(seq)})"
            )
        for idx, item in enumerate(ops):
            if item not in VALID_OPS:
                raise ValueError(f"Unsupported op {item!r} at index {idx}")

    lines = [TRACE_HEADER]
    cycle = cycle_start
    for step, (var_idx, access_op) in enumerate(zip(seq, ops)):
        if type(var_idx) is not int or var_idx not in addr_map:
            raise ValueError(
                f"Variable {var_idx!r} at access {step} is not present in placement"
            )
        addr = addr_map[var_idx]
        lines.append(f"{cycle} {access_op} 0x{addr:x} {ZERO_DATA_BLOCK} {thread_id}")
        cycle += cycle_step
    return lines


def write_nvt_trace(
    output_path: str | Path,
    dbcs: Sequence[Sequence[int | None]],
    seq: Sequence[int],
    num_domains: int,
    *,
    op: str | Sequence[str] = "R",
    cycle_start: int = 0,
    cycle_step: int = 1,
    thread_id: int = 0,
    cacheline_size: int = CACHELINE_SIZE,
) -> Path:
    """Write an RTSim .nvt trace file and return its Path."""
    lines = generate_nvt_lines(
        dbcs,
        seq,
        num_domains,
        op=op,
        cycle_start=cycle_start,
        cycle_step=cycle_step,
        thread_id=thread_id,
        cacheline_size=cacheline_size,
    )
    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="ascii")
    return path
