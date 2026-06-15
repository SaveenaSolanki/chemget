"""Parallel processing utilities for chemget."""

from __future__ import annotations

import multiprocessing
from collections.abc import Callable, Iterator
from typing import TypeVar

from tqdm.auto import tqdm

from chemget.config import get_config

T = TypeVar("T")
R = TypeVar("R")


def batch_iterate(items: list[T], batch_size: int = 100) -> Iterator[list[T]]:
    """Yield successive batches from *items*."""
    for i in range(0, len(items), batch_size):
        yield items[i : i + batch_size]


def with_progress(
    items: list[T],
    desc: str = "Processing",
    disable: bool | None = None,
) -> Iterator[T]:
    """Wrap an iterable with a ``tqdm`` progress bar.

    Respects the ``progress_bar`` config setting.
    """
    cfg = get_config()
    if disable is None:
        disable = cfg.quiet or not cfg.progress_bar
    yield from tqdm(items, desc=desc, disable=disable)


def parallel_map(
    func: Callable[[T], R],
    items: list[T],
    num_workers: int | None = None,
    desc: str = "Processing",
) -> list[R]:
    """Apply *func* to *items* in parallel using a process pool.

    Falls back to sequential execution when *num_workers* is 1.
    """
    cfg = get_config()
    n_workers = num_workers or cfg.num_workers

    if n_workers <= 1:
        return [func(item) for item in with_progress(items, desc=desc)]

    results: list[R] = []
    with multiprocessing.Pool(n_workers) as pool:
        for result in with_progress(
            pool.imap(func, items),
            desc=desc,
        ):
            results.append(result)
    return results
