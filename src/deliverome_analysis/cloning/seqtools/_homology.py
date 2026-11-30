"""Barcode swap risk estimation and k-mer shared-tract homology indexing."""

from __future__ import annotations

import math
from typing import Any, NamedTuple

import numpy as np

WALTON_SWAP_K = 5.3e-4


def barcode_swap_rate(distance_bp: int, k: float = WALTON_SWAP_K) -> float:
    """Predicted fraction of barcodes that end up on the wrong member.

    ``distance_bp`` is the shared tract separating the two member-specific elements —
    for a barcoded ORF library, the sequence between where the ORFs stop differing and
    where the barcode begins. That is what a switch has to land in to go unnoticed.
    """
    if distance_bp < 0:
        raise ValueError("distance must not be negative")
    return 0.5 * (1 - math.exp(-2 * k * distance_bp))


class SwapRisk(NamedTuple):
    """Worst-case barcode/ORF reassortment across a library."""

    distance_bp: int
    rate: float
    members: tuple[str, str]

    def describe(self) -> str:
        a, b = self.members
        return (
            f"{self.distance_bp} bp shared between the ORF and the barcode "
            f"({a} vs {b}) -> {self.rate:.1%} predicted swapping"
        )


def longest_shared_tract(a: str, b: str) -> tuple[int, int, int]:
    """Longest run of identical bases anywhere in two sequences: (length, i, j).

    Continuous identity is what a template switch needs: a switch inside a shared run
    is seamless, and one outside it leaves a mismatch. So the longest continuous tract
    is the library's recombination substrate, wherever it falls -- a conserved region
    between two paralogues counts as much as a shared vector cassette.

    Binary search over the length with a set of substrings, not the O(n*m) dynamic
    program: at library scale the quadratic version is the difference between seconds
    and hours, and thousands of pairs have to be screened to find the few that matter.
    """
    lo, hi = 0, min(len(a), len(b))
    best = (0, 0, 0)
    while lo < hi:
        mid = (lo + hi + 1) // 2
        seen: dict[str, int] = {}
        for i in range(len(a) - mid + 1):
            seen.setdefault(a[i : i + mid], i)
        hit = None
        for j in range(len(b) - mid + 1):
            at = seen.get(b[j : j + mid])
            if at is not None:
                hit = (mid, at, j)
                break
        if hit:
            best, lo = hit, mid
        else:
            hi = mid - 1
    return best


def barcode_swap_risk(members: dict[str, tuple[str, str]], *, k: float = WALTON_SWAP_K) -> SwapRisk:
    """Worst-case swap risk over every pair in ``members``.

    ``members`` maps a name to ``(construct_sequence, barcode)``. For each pair the
    shared tract is the run of identical bases ending where each member's barcode
    begins; the pair with the longest such run sets the library's risk, because one
    recombinogenic pair is enough to mislabel cells.
    """
    if len(members) < 2:
        raise ValueError("need at least two members to have a pair to swap between")
    worst = (-1, ("", ""))
    names = sorted(members)
    for i, x in enumerate(names):
        sx, bx = members[x]
        ix = sx.find(bx)
        if ix < 0:
            raise ValueError(f"{x}: barcode {bx} is not in its construct")
        for y in names[i + 1 :]:
            sy, by = members[y]
            iy = sy.find(by)
            if iy < 0:
                raise ValueError(f"{y}: barcode {by} is not in its construct")
            n = 0
            while n < min(ix, iy) and sx[ix - 1 - n] == sy[iy - 1 - n]:
                n += 1
            if n > worst[0]:
                worst = (n, (x, y))
    return SwapRisk(worst[0], barcode_swap_rate(worst[0], k), worst[1])


_TRACT_BASE = np.uint64(0x9E3779B97F4A7C15)  # odd 64-bit multiplier; arithmetic wraps mod 2**64
_TRACT_CODE: dict[str, int] = {"A": 1, "C": 2, "G": 3, "T": 4}
_TRACT_LADDER_STEP = 16


class TractIndex:
    """Polynomial hashes of every substring of every DNA window, vectorized over the pool.

    With ``y[k] = x[k] * B**k`` and ``S`` its running sum, ``S[p+L] - S[p]`` is a substring's
    hash times ``B**p``; multiplying by ``B**(N-p)`` puts every substring on the same footing,
    so equal substrings get equal values wherever they sit. All arithmetic wraps mod 2**64.
    """

    def __init__(self, windows: list[str], owners: list[int]) -> None:
        self.windows = windows
        lens = np.array([len(w) for w in windows], dtype=np.int64)
        self.lens = lens
        self.starts = np.concatenate([[0], np.cumsum(lens + 1)[:-1]]).astype(np.int64)
        text = "\x00".join(windows) + "\x00"
        codes = np.frombuffer(text.encode(), dtype=np.uint8)
        x = np.zeros(len(codes), dtype=np.uint64)
        for ch, v in _TRACT_CODE.items():
            x[codes == ord(ch)] = v
        n = len(codes)
        with np.errstate(over="ignore"):
            self.pw = np.cumprod(np.full(n + 1, _TRACT_BASE, dtype=np.uint64))
            self.pw = np.concatenate([[np.uint64(1)], self.pw[:-1]])
            self.cum = np.concatenate([[np.uint64(0)], np.cumsum(x * self.pw[:n])])
        self.n = n
        self.window_at = np.repeat(np.arange(len(windows), dtype=np.int64), lens + 1)
        self.owner_at = np.repeat(np.asarray(owners, dtype=np.int64), lens + 1)
        self.pos = np.arange(n, dtype=np.int64) - np.repeat(self.starts, lens + 1)

    def table(
        self, length: int
    ) -> tuple[
        np.ndarray[Any, Any],
        np.ndarray[Any, Any],
        np.ndarray[Any, Any],
        np.ndarray[Any, Any],
    ]:
        """``(hash, window, owner, start)`` of every in-window L-mer, sorted by hash, owner."""
        p = np.arange(self.n - length + 1, dtype=np.int64)
        p = p[self.pos[p] + length <= self.lens[self.window_at[p]]]
        with np.errstate(over="ignore"):
            h = (self.cum[p + length] - self.cum[p]) * self.pw[self.n - p]
        own = self.owner_at[p]
        order = np.lexsort((own, h))
        return h[order], self.window_at[p][order], own[order], p[order]

    @staticmethod
    def groups(
        h: np.ndarray[Any, Any], own: np.ndarray[Any, Any]
    ) -> tuple[np.ndarray[Any, Any], np.ndarray[Any, Any]]:
        """Per element: its hash group's first and last index (groups sorted by owner)."""
        edge = np.concatenate([[True], h[1:] != h[:-1]])
        gid = np.cumsum(edge) - 1
        first = np.nonzero(edge)[0]
        last = np.concatenate([first[1:], [len(h)]]) - 1
        return first[gid], last[gid]

    def shared(self, length: int) -> np.ndarray[Any, Any]:
        """Per window: a window of a different owner sharing one of its L-mers, or -1."""
        h, win, own, _ = self.table(length)
        out = np.full(len(self.windows), -1, dtype=np.int64)
        if len(h):
            f, last = self.groups(h, own)
            multi = own[f] != own[last]
            other = np.where(own[f] != own, win[f], win[last])
            out[win[multi]] = other[multi]
        return out

    def confirm(self, i: int, j: int, length: int) -> bool:
        """Window ``j`` really holds a length-``length`` substring of window ``i``."""
        wi, wj = self.windows[i], self.windows[j]
        return any(wi[q : q + length] in wj for q in range(len(wi) - length + 1))


def longest_shared_across_pool(
    windows: list[str], owners: list[int] | None = None
) -> tuple[list[int], list[int | None]]:
    """Per window, the longest substring it shares with a window of another owner, and that partner.

    Pass ``owners`` to ignore matches between arms of the same member (same owner id); when
    omitted, every window is its own owner. Uses a coarse ladder pass followed by a parallel
    binary search over ``TractIndex``, and confirms every winning pair against the raw strings
    so a 64-bit hash collision raises rather than reporting a false match.
    """
    if not windows:
        return [], []
    own = list(range(len(windows))) if owners is None else owners
    if len(own) != len(windows):
        raise ValueError("owners must have the same length as windows")
    idx = TractIndex(windows, own)
    n = len(windows)
    lo = np.zeros(n, dtype=np.int64)
    hi = np.array([len(w) + 1 for w in windows], dtype=np.int64)
    partner = np.full(n, -1, dtype=np.int64)

    def trial(length: int, who: np.ndarray[Any, Any]) -> None:
        got = idx.shared(length)[who]
        ok = got >= 0
        lo[who[ok]] = length
        partner[who[ok]] = got[ok]
        hi[who[~ok]] = np.minimum(hi[who[~ok]], length)

    for length in range(_TRACT_LADDER_STEP, int(hi.max()), _TRACT_LADDER_STEP):
        who = np.nonzero((lo < length) & (length < hi))[0]
        if len(who):
            trial(length, who)
    while True:
        active = np.nonzero(hi - lo > 1)[0]
        if len(active) == 0:
            break
        mid = (lo[active] + hi[active]) // 2
        for m in np.unique(mid):
            trial(int(m), active[mid == m])
    out: list[int | None] = []
    for i in range(n):
        j = int(partner[i])
        if lo[i] > 0 and j >= 0 and not idx.confirm(i, j, int(lo[i])):
            raise AssertionError(f"hash collision between windows {i} and {j}")
        out.append(j if lo[i] > 0 and j >= 0 else None)
    return lo.tolist(), out
