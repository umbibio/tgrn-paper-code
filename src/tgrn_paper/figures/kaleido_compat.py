"""Make fig.write_image() work on plotly 5.24 with kaleido 1.x (see src/tgrn_paper/NOTICE).

plotly < 6 calls the image export through the "scope" interface of kaleido 0.2. Kaleido 1.x removed
that interface, so fig.write_image() stops with "requires the kaleido package". Kaleido 1.x has its
own interface (kaleido.write_fig_sync), which accepts plotly 5 figures. This module routes
plotly.io.write_image and plotly.io.to_image to that interface. It also starts one Chrome process
for all the exports of a run.

The published panels were made with plotly 5.24.1 and kaleido 1.4.0, which render with a current
headless Chrome. Kaleido 0.2.1 would render with a Chromium of 2021, with other text metrics.

The start of Chrome and the first export have a time limit: 60 s, or the number of seconds in the
environment variable TGRN_CHROME_TIMEOUT. When Chrome does not start in that time, or when it stops
at the start, the run stops with a message (ChromeDidNotStart) and does not hang. The later exports
have no time limit.

On plotly >= 6 the module does nothing.

Import the module before the first export:

    from tgrn_paper.figures import kaleido_compat  # noqa: F401
"""
from __future__ import annotations

import os
import sys
import threading
import time

import plotly

__all__ = ["PATCHED", "PLOTLY_VERSION", "ChromeDidNotStart", "CHROME_TIMEOUT_ENV"]

PLOTLY_VERSION = plotly.__version__
_MAJOR = int(PLOTLY_VERSION.split(".")[0])

PATCHED = False

CHROME_TIMEOUT_ENV = "TGRN_CHROME_TIMEOUT"
_DEFAULT_TIMEOUT = 60.0
MESSAGE = ("Chrome did not start. Rerun with --no-images, then verify.py --no-images. "
           "See README, Run.")


class ChromeDidNotStart(SystemExit):
    """Chrome (kaleido) did not start or did not finish the first export in time."""


def _timeout() -> float:
    raw = os.environ.get(CHROME_TIMEOUT_ENV, "").strip()
    if not raw:
        return _DEFAULT_TIMEOUT
    try:
        value = float(raw)
    except ValueError:
        raise SystemExit(f"{CHROME_TIMEOUT_ENV} must be a number of seconds, not {raw!r}") from None
    if value <= 0:
        raise SystemExit(f"{CHROME_TIMEOUT_ENV} must be more than 0, not {raw!r}")
    return value


def _install() -> None:
    global PATCHED

    import warnings

    with warnings.catch_warnings():
        # kaleido warns on import that write_image() does not work with plotly < 6. This module
        # fixes exactly that, so the warning is not useful here.
        warnings.filterwarnings(
            "ignore", message=r"(?s).*not compatible with this version of Kaleido.*",
            category=UserWarning)
        import kaleido
    import plotly.io as pio

    def _opts(format=None, scale=None, width=None, height=None):
        opts = {}
        if format is not None:
            opts["format"] = str(format).lstrip(".")
        if scale is not None:
            opts["scale"] = scale
        if width is not None:
            opts["width"] = width
        if height is not None:
            opts["height"] = height
        return opts or None

    def _ensure_server():
        """Start one Chrome process for the whole run. It closes at exit."""
        if not kaleido._global_server.is_running():   # noqa: SLF001
            kaleido.start_sync_server(silence_warnings=True)

    first = {"done": False}

    def _first_call(fn, *args, **kwargs):
        """Run the first export with a time limit. Stop with MESSAGE when Chrome does not start.

        The export runs in a helper thread. The main thread waits for it, and stops when the time
        limit is over or when the kaleido server thread ends (Chrome stopped at the start). Without
        this, kaleido waits forever for an answer of the server thread.
        """
        limit = _timeout()
        result: dict = {}
        server_errors: list = []
        hook = threading.excepthook

        def quiet_hook(hook_args):
            # Keep the traceback of the failed server thread out of the console. Its last line goes
            # into the message.
            server = getattr(kaleido._global_server, "_thread", None)   # noqa: SLF001
            if server is not None and hook_args.thread is server:
                server_errors.append(hook_args.exc_value)
            else:
                hook(hook_args)

        def work():
            try:
                _ensure_server()
                result["value"] = fn(*args, **kwargs)
            except BaseException as e:   # noqa: BLE001
                result["error"] = e

        threading.excepthook = quiet_hook
        try:
            worker = threading.Thread(target=work, name="tgrn-first-export", daemon=True)
            worker.start()
            end = time.monotonic() + limit
            reason = ""
            while worker.is_alive():
                worker.join(0.2)
                if not worker.is_alive():
                    break
                server = getattr(kaleido._global_server, "_thread", None)   # noqa: SLF001
                if server is not None and not server.is_alive():
                    worker.join(0.5)
                    if worker.is_alive():
                        reason = "Chrome stopped at the start"
                        break
                if time.monotonic() > end:
                    reason = f"no answer in {limit:g} s"
                    break
        finally:
            threading.excepthook = hook
        if reason:
            # The server thread hangs or is dead. Mark it as closed, so that kaleido does not wait
            # for it at exit. Both threads are daemon threads and end with the process.
            kaleido._global_server._initialized = False   # noqa: SLF001
            detail = ""
            if server_errors:
                e = server_errors[-1]
                text = e.args[0] if getattr(e, "args", None) else str(e)
                detail = f" ({type(e).__name__}: {text})"
            hint = "" if server_errors else (
                f" To wait longer, set {CHROME_TIMEOUT_ENV} (seconds, now {limit:g}).")
            print(f"kaleido: {reason}{detail}.{hint}", file=sys.stderr)
            raise ChromeDidNotStart(MESSAGE)
        if "error" in result:
            raise result["error"]
        first["done"] = True
        return result.get("value")

    def _export(fn, *args, **kwargs):
        if first["done"]:
            _ensure_server()
            return fn(*args, **kwargs)
        return _first_call(fn, *args, **kwargs)

    def write_image(fig, file, format=None, scale=None, width=None, height=None,
                    validate=True, engine=None, **kwargs):
        """Replacement for plotly 5's pio.write_image, with kaleido 1.x."""
        if not isinstance(file, (str, bytes)) and not hasattr(file, "__fspath__"):
            raise NotImplementedError(
                f"kaleido_compat writes only to a path, not to {type(file).__name__}")
        if engine not in (None, "auto", "kaleido"):
            raise NotImplementedError(f"kaleido_compat supports only the kaleido engine, not {engine!r}")
        # cancel_on_error=True: otherwise kaleido returns the exceptions instead of raising them,
        # and a failed export looks like a success.
        _export(kaleido.write_fig_sync, fig, path=file, opts=_opts(format, scale, width, height),
                cancel_on_error=True)

    def to_image(fig, format=None, scale=None, width=None, height=None,
                 validate=True, engine=None, **kwargs):
        """Replacement for plotly 5's pio.to_image, with kaleido 1.x."""
        if engine not in (None, "auto", "kaleido"):
            raise NotImplementedError(f"kaleido_compat supports only the kaleido engine, not {engine!r}")
        return _export(kaleido.calc_fig_sync, fig, opts=_opts(format, scale, width, height))

    pio.write_image = write_image
    pio.to_image = to_image
    PATCHED = True


if _MAJOR < 6:
    _install()
