"""Make fig.write_image() work on plotly 5.24 with kaleido 1.x (see src/tgrn_paper/NOTICE).

plotly < 6 calls the image export through the "scope" interface of kaleido 0.2. Kaleido 1.x removed
that interface, so fig.write_image() stops with "requires the kaleido package". Kaleido 1.x has its
own interface (kaleido.write_fig_sync), which accepts plotly 5 figures. This module routes
plotly.io.write_image and plotly.io.to_image to that interface. It also starts one Chrome process
for all the exports of a run.

The published panels were made with plotly 5.24.1 and kaleido 1.4.0, which render with a current
headless Chrome. Kaleido 0.2.1 would render with a Chromium of 2021, with other text metrics.

On plotly >= 6 the module does nothing.

Import the module before the first export:

    from tgrn_paper.figures import kaleido_compat  # noqa: F401
"""
from __future__ import annotations

import plotly

__all__ = ["PATCHED", "PLOTLY_VERSION"]

PLOTLY_VERSION = plotly.__version__
_MAJOR = int(PLOTLY_VERSION.split(".")[0])

PATCHED = False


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

    def write_image(fig, file, format=None, scale=None, width=None, height=None,
                    validate=True, engine=None, **kwargs):
        """Replacement for plotly 5's pio.write_image, with kaleido 1.x."""
        if not isinstance(file, (str, bytes)) and not hasattr(file, "__fspath__"):
            raise NotImplementedError(
                f"kaleido_compat writes only to a path, not to {type(file).__name__}")
        if engine not in (None, "auto", "kaleido"):
            raise NotImplementedError(f"kaleido_compat supports only the kaleido engine, not {engine!r}")
        _ensure_server()
        # cancel_on_error=True: otherwise kaleido returns the exceptions instead of raising them,
        # and a failed export looks like a success.
        kaleido.write_fig_sync(fig, path=file, opts=_opts(format, scale, width, height),
                               cancel_on_error=True)

    def to_image(fig, format=None, scale=None, width=None, height=None,
                 validate=True, engine=None, **kwargs):
        """Replacement for plotly 5's pio.to_image, with kaleido 1.x."""
        if engine not in (None, "auto", "kaleido"):
            raise NotImplementedError(f"kaleido_compat supports only the kaleido engine, not {engine!r}")
        _ensure_server()
        return kaleido.calc_fig_sync(fig, opts=_opts(format, scale, width, height))

    pio.write_image = write_image
    pio.to_image = to_image
    PATCHED = True


if _MAJOR < 6:
    _install()
