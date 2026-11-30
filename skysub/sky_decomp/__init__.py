import contextlib
import io
import socket
from unittest import mock

# Bound optional network waits triggered by DRP/Astroquery imports.
socket.setdefaulttimeout(3)

# lvmdrp imports astroquery.gaia, whose module-level client downloads the status page of the ESA Gaia archive and
# prints it. Load that module first with the request refused and its output dropped; later imports reuse it.
try:
    with (mock.patch('astroquery.utils.tap.conn.tapconn.TapConn.execute_tapget', side_effect=OSError),
          contextlib.redirect_stdout(io.StringIO())):
        import astroquery.gaia  # noqa: F401
except ImportError:
    pass
