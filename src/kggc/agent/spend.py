"""Hard spend cap for paid LLM calls.

Before a request is sent its worst-case cost is reserved; a request that could take the total over
the cap is never sent. Afterwards the reservation is replaced by the billed usage. A failed request
of unknown billing status (a timeout) keeps its full reservation, so the ledger can only
over-estimate. The ledger is a JSON file, so the cap holds across restarts (one process at a time).
"""

from __future__ import annotations

import fcntl
import json
import os
import threading
from pathlib import Path


class SpendCapReached(RuntimeError):
    pass


class SpendLedger:
    def __init__(self, path: str | Path, cap: float, price_in: float, price_out: float) -> None:
        self.path, self.cap = Path(path), cap
        self.pin, self.pout = price_in / 1e6, price_out / 1e6  # prices are USD per million tokens
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self._lock = threading.Lock()
        self._proc = open(
            self.path.with_suffix(".lock"), "w"
        )  # noqa: SIM115 (held for process life)
        fcntl.flock(self._proc, fcntl.LOCK_EX | fcntl.LOCK_NB)
        old = json.loads(self.path.read_text()) if self.path.exists() else {}
        # reservations left by a crashed process stay charged
        self.spent = float(old.get("spent", 0.0)) + float(old.get("reserved", 0.0))
        self.reserved = 0.0
        self.calls = int(old.get("calls", 0))
        self.ptok, self.ctok = int(old.get("prompt_tokens", 0)), int(
            old.get("completion_tokens", 0)
        )

    @classmethod
    def from_env(cls) -> SpendLedger | None:
        cap = os.environ.get("KGGC_LLM_SPEND_CAP")
        if not cap:
            return None
        return cls(
            os.environ["KGGC_LLM_LEDGER"],
            float(cap),
            float(os.environ["KGGC_LLM_PRICE_IN"]),
            float(os.environ["KGGC_LLM_PRICE_OUT"]),
        )

    def _save(self) -> None:
        tmp = self.path.with_suffix(".tmp")
        tmp.write_text(
            json.dumps(
                {
                    "cap": self.cap,
                    "spent": round(self.spent, 6),
                    "reserved": round(self.reserved, 6),
                    "calls": self.calls,
                    "prompt_tokens": self.ptok,
                    "completion_tokens": self.ctok,
                }
            )
        )
        tmp.replace(self.path)

    def reserve(self, prompt_chars: int, max_tokens: int) -> float:
        # 2 characters per token is a deliberately pessimistic bound for this JSON-heavy text
        amount = prompt_chars / 2 * self.pin + max_tokens * self.pout
        with self._lock:
            if self.spent + self.reserved + amount > self.cap:
                raise SpendCapReached(f"spent {self.spent:.2f} of cap {self.cap:.2f}")
            self.reserved += amount
            self._save()
        return amount

    def settle(self, amount: float, prompt_tokens: int, completion_tokens: int) -> None:
        with self._lock:
            self.reserved -= amount
            self.spent += prompt_tokens * self.pin + completion_tokens * self.pout
            self.ptok, self.ctok = self.ptok + prompt_tokens, self.ctok + completion_tokens
            self.calls += 1
            self._save()

    def release(self, amount: float, billed_unknown: bool) -> None:
        with self._lock:
            self.reserved -= amount
            if billed_unknown:
                self.spent += amount
            self._save()
