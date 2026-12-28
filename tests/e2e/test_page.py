"""Tests the page in a real browser.

usage: python tests/e2e/test_page.py [chromium|firefox|webkit] [folder for screenshots]

Needs a web build, the packed data, and "playwright install chromium". Exits with 77, which CTest shows as skipped, if
one of them isn't there.
"""

import json
import sys
import threading
import time
from pathlib import Path

from serve import WEB, start_server

try:
    from playwright.sync_api import Error, expect, sync_playwright
except ImportError:
    print("Playwright isn't installed")
    sys.exit(77)

SLOW = ("A000720", "10000000000000")  # counts the primes up to 10^13


def fill(page, sequence, n):
    page.get_by_label("Sequence", exact=True).fill(sequence)
    page.get_by_label("n", exact=True).fill(n)


def calculate(page, sequence, n):
    fill(page, sequence, n)
    page.get_by_role("button", name="Calculate").click()


def set_limits(page, seconds=None, digits=None):
    if not page.locator("#limits").evaluate("element => element.open"):
        page.get_by_text("Limits", exact=True).click()
    if seconds:
        page.get_by_label("Seconds").fill(str(seconds))
    if digits:
        page.get_by_label("Digits", exact=True).fill(str(digits))


def value(page):
    return page.locator("#value").inner_text().replace("\n", "")


def test_opens_ready_to_use(page):
    expect(page.locator("#sequence-about")).to_contain_text("Fibonacci numbers")
    expect(page.locator("#sequence-about")).to_contain_text("Starts at n = 0")
    snapshot = json.loads((WEB / "data" / "snapshot.json").read_text())
    expect(page.locator("#sequence-count")).to_have_text(f"{snapshot['sequences']:,}")
    assert not any("/names/" in url for url in page.requested), "the names were downloaded before a search"
    expect(page.get_by_role("link", name="A000045 in the OEIS")).to_have_attribute("href", "https://oeis.org/A000045")


def test_first_terms(page):
    first = page.locator("#first-terms li")
    expect(first.nth(7)).to_have_text("713")  # n = 7, and the 7th Fibonacci number
    calculate(page, "A000045", "7")
    expect(page.locator("#first-terms li.asked")).to_have_text("713")
    calculate(page, "A000001", "5")  # not available
    expect(page.locator("#problem")).to_be_visible()
    expect(first).to_have_count(0)
    calculate(page, "A000045", "100")
    expect(first.nth(7)).to_have_text("713")
    expect(page.locator("#first-terms li.asked")).to_have_count(0)


def test_published_term(page):
    calculate(page, "A000045", "10")
    expect(page.locator("#result-title")).to_have_text("a(10) =")
    assert value(page) == "55"
    expect(page.locator("#trust")).to_contain_text("Published")
    expect(page.locator("#trust")).to_contain_text("matches it")
    expect(page.locator("#announcement")).to_contain_text("Published")


def test_sequence_from_a_table(page):
    calculate(page, "a1157", "1000")
    expect(page.locator("#trust")).to_contain_text("Native")
    assert value(page) == "1383460"  # 1^2 + 2^2 + 4^2 + ... + 500^2 + 1000^2


def test_recurrence_from_the_data_files(page):
    calculate(page, "A000073", "1000")  # Tribonacci numbers, proven
    expect(page.locator("#trust")).to_contain_text("Native")
    page.get_by_text("How it was computed").click()
    expect(page.locator("#method")).to_contain_text("a(n) = a(n-1) + a(n-2) + a(n-3)")
    # change a proven recurrence into a conjectured one on its way to the page
    page.route("**/data/tables/000.csv",
               lambda route: route.fulfill(body="sequence,offset,kind,status,coefficients,first_terms,formula\n"
                                             "A000126,1,recurrence,unproven,3 -2 -1 1,1 2 4 8,\n"))
    page.reload()
    calculate(page, "A000126", "1000")
    expect(page.locator("#trust")).to_contain_text("Unproven")
    expect(page.locator("#trust")).to_contain_text("it may still be wrong here")
    calculate(page, "A000126", "36..37")
    expect(page.locator("#legend")).to_contain_text("Unproven")


def test_native_term(page):
    calculate(page, "A000040", "1000000")
    expect(page.locator("#trust")).to_contain_text("Native")
    assert value(page) == "15485863"
    page.get_by_text("How it was computed").click()
    expect(page.locator("#method")).to_contain_text("Riemann")


def test_long_value(page):
    calculate(page, "A000045", "10000")
    expect(page.locator("#facts")).to_contain_text("2,090 digits")
    assert "more digits" in value(page)
    page.get_by_role("button", name="Show all digits").click()
    lines = page.locator("#value pre").inner_text().split("\n")
    assert len(lines[0].split()) > 5, "the rows don't use the width of the page"
    digits = "".join("".join(line.split()[1:]) for line in lines)
    assert digits.startswith("336447648764") and len(digits) == 2090
    expect(page.get_by_role("button", name="Show all digits")).to_be_hidden()


def test_range(page):
    calculate(page, "A000142", "0..10")
    expect(page.locator("#legend")).to_contain_text("Published")
    rows = page.locator("#rows tr")
    expect(rows).to_have_count(11)
    expect(rows.nth(10)).to_contain_text("3628800")


def test_search(page):
    field = page.get_by_label("Sequence", exact=True)
    files = json.loads((WEB / "data" / "snapshot.json").read_text())["name_files"]
    downloaded = lambda: [url for url in page.requested if "/names/" in url]
    field.fill("numbers")  # plenty of these in the first file, so it doesn't need another one
    expect(page.get_by_role("option")).to_have_count(20)
    assert len(downloaded()) == 1, downloaded()
    before = page.get_by_role("button", name="Calculate").bounding_box()
    field.fill("partition numbers")
    assert page.get_by_role("button", name="Calculate").bounding_box() == before, "the form moved while typing"
    expect(page.get_by_role("option").first).to_contain_text("A000041")
    field.press("ArrowDown")
    expect(field).to_have_attribute("aria-activedescendant", "match-0")
    field.press("Enter")
    expect(field).to_have_value("A000041")
    expect(page.locator("#sequence-about")).to_contain_text("number of partitions")
    expect(page.get_by_label("n", exact=True)).to_be_focused()
    field.fill("zzzz qqqq")
    expect(page.get_by_role("listbox")).to_contain_text("No available sequence")
    assert len(downloaded()) == len(files), downloaded()  # each one once


def test_cancel(page):
    set_limits(page, seconds=100)
    calculate(page, *SLOW)
    page.get_by_role("button", name="Cancel").click()
    expect(page.locator("#busy")).to_be_hidden()
    expect(page.locator("#result")).to_be_hidden()
    calculate(page, "A000045", "10")  # and it still works afterwards
    expect(page.locator("#result-title")).to_have_text("a(10) =")


def test_time_limit(page):
    set_limits(page, seconds=1)
    calculate(page, *SLOW)
    expect(page.locator("#problem")).to_contain_text("The time ran out")
    expect(page.locator("#problem")).to_contain_text("1 s")
    page.get_by_role("button", name="Try again with 6 seconds").click()
    expect(page.locator("#problem")).to_be_hidden()
    expect(page.get_by_label("Seconds")).to_have_value("6")
    page.get_by_role("button", name="Cancel").click()


def test_digit_limit(page):
    set_limits(page, digits=1000)
    calculate(page, "A000142", "1000")
    expect(page.locator("#problem")).to_contain_text("limit of 1000 digits")
    page.get_by_role("button", name="Try again with 10,000 digits").click()
    expect(page.locator("#facts")).to_contain_text("2,568 digits")


def test_not_available(page):
    calculate(page, "A000001", "5")
    expect(page.locator("#problem")).to_contain_text("isn't available yet")
    expect(page.locator("#problem")).to_contain_text("A000001 has no algorithm")
    expect(page.locator("#problem").get_by_role("link")).to_have_attribute("href", "https://oeis.org/A000001")


def test_below_offset(page):
    calculate(page, "A000040", "0")
    expect(page.locator("#problem")).to_contain_text("A000040 starts at n = 1")


def test_bad_input(page):
    calculate(page, "A000040", "1.5")
    expect(page.locator("#problem")).to_contain_text("not a whole number")
    calculate(page, "fibonacci", "5")
    expect(page.locator("#problem")).to_contain_text("pick a sequence from the list")


def test_disagreement(page):
    # almost no native sequence disagrees with the OEIS, so change a published term on its way to the page
    page.route("**/data/terms/001.txt", lambda route: route.fulfill(body="A001157 1 1,5,99 Changed for this test.\n"))
    calculate(page, "A001157", "3")
    expect(page.locator("#result-title")).to_have_text("a(3) =")
    assert value(page) == "99"
    expect(page.locator("#disagrees")).to_be_visible()


def test_old_browser(page):
    # an old browser refuses the calculator because of instructions that it doesn't know, like this one
    unknown = b"\0asm\1\0\0\0" + b"\1\4\1\x60\0\0" + b"\3\2\1\0" + b"\x0a\5\1\3\0\xff\x0b"
    page.expected_errors += "CompileError", "falling back to ArrayBuffer"
    # only reload when everything is there: WebKit reports downloads that a reload cuts off as errors
    expect(page.locator("#first-terms li").first).to_be_visible()
    page.route("**/calculator.wasm", lambda route: route.fulfill(body=unknown, content_type="application/wasm"))
    # the first request comes late, so the calculator has already failed by then
    page.add_init_script("""
        const post = Worker.prototype.postMessage;
        Worker.prototype.postMessage = function (message) { setTimeout(() => post.call(this, message), 300); };
    """)
    page.reload()
    calculate(page, "A000045", "10")
    expect(page.locator("#problem-detail")).to_contain_text("This browser is too old to run the calculator.")


def test_about(page):
    page.get_by_role("button", name="About").click()
    about = page.get_by_role("dialog", name="About Sequence Calculator")
    expect(about).to_contain_text("not affiliated with the OEIS")
    year = json.loads((WEB / "data" / "snapshot.json").read_text())["oeis_date"][:4]
    expect(about.locator("#snapshot")).to_contain_text(f", {year}")
    for label in ("Published", "Native", "Unproven"):
        expect(about.locator(f"dt[data-trust={label}]")).to_be_visible()
    expect(about.get_by_role("link", name="GNU General Public License, version 3")).to_be_visible()
    expect(about.get_by_role("link", name="source code")).to_be_visible()
    for link in about.get_by_role("link").all():  # the licenses are files of this site
        href = link.get_attribute("href")
        assert href.startswith("https://") or (WEB / href).exists(), href
    page.keyboard.press("Escape")
    expect(about).to_be_hidden()
    expect(page.get_by_role("button", name="About")).to_be_focused()


def test_offline(page):
    # with a server of its own, which then stops
    server = start_server()
    threading.Thread(target=server.serve_forever, daemon=True).start()
    context = page.context.browser.new_context(service_workers="allow")
    page = context.new_page()
    page.goto(server.address)
    expect(page.locator("#first-terms li").first).to_be_visible()  # A000045, opened before the service worker started
    calculate(page, "A000073", "1000")
    expect(page.locator("#result")).to_be_visible()
    tribonacci = value(page)
    # Every file is kept shortly after it arrives. These two sequences are in the same files.
    kept = "caches.open('sequence-calculator').then(cache => cache.keys()).then(all => all.map(request => request.url))"
    deadline = time.monotonic() + 10
    while not any(url.endswith("/terms/000.txt") for url in page.evaluate(kept)):
        assert time.monotonic() < deadline, page.evaluate(kept)
        page.wait_for_timeout(50)
    server.shutdown()
    server.server_close()

    page.goto(server.address + "?s=A000073&n=1000")
    expect(page.locator("#result")).to_be_visible()
    assert value(page) == tribonacci
    expect(page.locator("#sequence-count")).not_to_have_text("many")
    assert page.evaluate("document.fonts.load('1em \"Page Math\"').then(fonts => fonts.length)") == 1
    calculate(page, "A000045", "10")
    expect(page.locator("#result-title")).to_have_text("a(10) =")
    calculate(page, "A300000", "5")  # never opened
    expect(page.locator("#problem")).to_contain_text("Check your connection")
    context.close()


def test_new_version_renews_the_kept_data(page):
    address = page.url
    context = page.context.browser.new_context(service_workers="allow")
    page = context.new_page()
    page.goto(address)
    page.evaluate("navigator.serviceWorker.ready.then(() => {})")
    # as if an older version had been here, with a data file that nothing asks for now
    page.evaluate("""async () => {
        const cache = await caches.open("sequence-calculator");
        await cache.put("calculator.wasm", new Response("old", { headers: { etag: "old" } }));
        await cache.put("data/terms/123.txt", new Response("old"));
    }""")
    page.reload()
    kept = "caches.match('data/terms/123.txt').then(file => file ? file.text() : 'old')"
    deadline = time.monotonic() + 10
    while page.evaluate(kept) == "old":
        assert time.monotonic() < deadline, "the old data file is still there"
        page.wait_for_timeout(50)
    assert page.evaluate(kept) == (WEB / "data" / "terms" / "123.txt").read_text(encoding="utf-8")
    context.close()


def test_shared_link(page):
    calculate(page, "A000108", "0..3")
    expect(page.locator("#rows tr")).to_have_count(4)
    page.goto(page.url)
    expect(page.locator("#rows tr")).to_have_count(4)
    expect(page.get_by_label("Sequence", exact=True)).to_have_value("A000108")


def test_narrow_screen(page):
    page.set_viewport_size({"width": 360, "height": 740})
    for sequence, n in (("A000045", "10000"), ("A000142", "0..40")):
        calculate(page, sequence, n)
        expect(page.locator("#result, #table").locator("visible=true")).to_have_count(1)
        width = page.evaluate("document.documentElement.scrollWidth")
        assert width <= 360, f"{sequence}: the page is {width} px wide"
        expect(page.locator("#result-title, #table-title").locator("visible=true")).to_be_in_viewport()


def test_large_text(page):
    page.set_viewport_size({"width": 360, "height": 740})
    page.evaluate("document.documentElement.style.fontSize = '200%'")
    for sequence, n in (("A000045", "10000"), ("A000142", "0..40"), ("A000040", "0")):
        calculate(page, sequence, n)
        expect(page.locator("#result, #table, #problem").locator("visible=true")).to_have_count(1)
        width = page.evaluate("document.documentElement.scrollWidth")
        assert width <= 360, f"{sequence}: the page is {width} px wide"
        cut = page.locator("#sequence").evaluate("input => input.scrollWidth - input.clientWidth")
        assert cut <= 0, f"{cut} px of the A-number are cut off"


def test_easy_to_tap(page):
    page.get_by_text("Limits", exact=True).click()
    calculate(page, "A000045", "10000")
    expect(page.locator("#result")).to_be_visible()
    for control in page.locator("button, input, summary").locator("visible=true").all():
        box = control.bounding_box()
        assert min(box["width"], box["height"]) >= 43.5, f"{control.evaluate('e => e.outerHTML')[:60]} is {box}"


def test_keyboard_only(page):
    page.keyboard.press("Tab")
    page.keyboard.press("Enter")  # About
    expect(page.get_by_role("dialog")).to_be_visible()
    page.keyboard.press("Escape")
    page.keyboard.press("Tab")
    expect(page.get_by_label("Sequence", exact=True)).to_be_focused()
    page.keyboard.press("ControlOrMeta+A")
    page.keyboard.type("prime numbers")
    expect(page.get_by_role("option").first).to_be_visible()
    page.keyboard.press("Enter")  # takes the first match, and goes on to n
    expect(page.get_by_label("n", exact=True)).to_be_focused()
    page.keyboard.type("5")
    page.keyboard.press("Tab")
    expect(page.get_by_role("button", name="Calculate")).to_be_focused()
    page.keyboard.press("Enter")
    expect(page.locator("#result-title")).to_have_text("a(5) =")


def test_enter_before_the_search_is_done(page):
    sequence, n = page.get_by_label("Sequence", exact=True), page.get_by_label("n", exact=True)
    page.route("**/data/names/*", lambda route: None)  # no answer until unroute
    sequence.fill("fibonacci numbers")
    expect(page.get_by_role("option")).to_have_text("Searching…")
    sequence.press("Enter")
    expect(page.locator("#problem")).to_be_hidden()
    page.unroute("**/data/names/*")
    expect(n).to_be_focused()
    expect(sequence).to_have_value("A000045")

    sequence.fill("prime numbers")  # now the names are there, but Enter comes before the pause that starts the search
    sequence.press("Enter")
    expect(n).to_be_focused()
    expect(sequence).to_have_value("A000040")

    sequence.fill("fibonacci numbers")
    expect(page.get_by_role("option").first).to_contain_text("A000045")
    sequence.press("ArrowDown")
    sequence.fill("A000142")  # the list still has the matches of the words
    sequence.press("Enter")
    expect(page.locator("#result")).to_be_visible()
    expect(sequence).to_have_value("A000142")


def take_screenshots(page, address, folder):
    shots = {
        "published": "?s=A000045&n=60", "long": "?s=A000045&n=10000", "range": "?s=A000142&n=0..20",
        "native": "?s=A000040&n=1000000", "unavailable": "?s=A005132&n=1000", "problem": "?s=A000040&n=0", "start": "",
    }
    for scheme in ("light", "dark"):
        page.emulate_media(color_scheme=scheme)
        for width in (1000, 360):
            page.set_viewport_size({"width": width, "height": 900})
            for name, query in shots.items():
                page.goto(address + query)
                page.wait_for_timeout(700)
                page.screenshot(path=Path(folder) / f"{name}-{scheme}-{width}.png", full_page=True)


def main():
    sys.stdout.reconfigure(encoding="utf-8")  # page texts have symbols that the Windows default can't print
    name = sys.argv[1] if len(sys.argv) > 1 else "chromium"
    if not (WEB / "calculator.wasm").exists() or not (WEB / "data" / "snapshot.json").exists():
        print("the web build or the packed data isn't there")
        sys.exit(77)
    server = start_server()
    threading.Thread(target=server.serve_forever, daemon=True).start()

    failed = 0
    with sync_playwright() as playwright:
        try:
            browser = getattr(playwright, name).launch()
        except Error:
            print(f"{name} isn't installed. Run: playwright install {name}")
            sys.exit(77)
        if len(sys.argv) > 2:
            take_screenshots(browser.new_page(), server.address, sys.argv[2])
            return
        tests = [(title, test) for title, test in globals().items() if title.startswith("test_")]
        for title, test in tests:
            # Requests through a service worker can't be changed on their way, which many tests do.
            context = browser.new_context(service_workers="block")
            page = context.new_page()
            page.set_default_timeout(10000)
            page.requested, page.expected_errors, complaints = [], ["404"], []
            page.on("request", lambda request, page=page: page.requested.append(request.url))
            page.on("console", lambda message, c=complaints: c.append(message.text) if message.type == "error" else None)
            page.on("pageerror", lambda error, c=complaints: c.append(str(error)))
            start = time.monotonic()
            try:
                page.goto(server.address)
                test(page)
                complaints = [text for text in complaints
                              if not any(expected in text for expected in page.expected_errors)]
                assert not complaints, f"errors in the console: {complaints}"
                print(f"passed  {title} ({time.monotonic() - start:.1f} s)")
            except Exception as error:  # report it and go on with the next test
                failed += 1
                print(f"FAILED  {title}\n{error}")
            context.close()
        browser.close()
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
