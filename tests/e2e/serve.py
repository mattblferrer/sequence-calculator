"""Serves web/ the way GitHub Pages will: as plain files under /sequence-calculator/.

usage: python tests/e2e/serve.py [port]        then open the address it prints
"""

import sys
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

WEB = Path(__file__).parent.parent.parent / "web"
PREFIX = "/sequence-calculator/"


class Handler(SimpleHTTPRequestHandler):
    extensions_map = {**SimpleHTTPRequestHandler.extensions_map, ".js": "text/javascript", ".wasm": "application/wasm"}

    def do_GET(self):
        if not self.path.startswith(PREFIX):
            self.send_response(302)
            self.send_header("Location", PREFIX)
            self.end_headers()
            return
        self.path = "/" + self.path[len(PREFIX) :]
        super().do_GET()

    def end_headers(self):
        self.send_header("Cache-Control", "no-cache")  # so a rebuilt page shows up on reload
        super().end_headers()

    def log_message(self, *_):
        pass


def start_server(port=0):
    """Port 0 means any free port. Returns the server; its address is in server.address."""
    server = ThreadingHTTPServer(("127.0.0.1", port), partial(Handler, directory=str(WEB)))
    server.address = f"http://127.0.0.1:{server.server_port}{PREFIX}"
    return server


if __name__ == "__main__":
    server = start_server(int(sys.argv[1]) if len(sys.argv) > 1 else 8000)
    print("Serving", server.address, "(Ctrl+C to stop)")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
