"""Post-render step (run by Quarto after every render, see _quarto.yml). It changes no text, figure, table or number.
Quarto's embed-resources writes the theme as <link href="data:text/css,...">, which the content security policy of the Research
Hub embed blocks; each such link is rewritten as an inline <style> block with the same CSS (the same rule as the house checker,
check_report_html.py --fix, written in Python so the folder needs nothing outside itself)."""
import base64, os, re, urllib.parse

files = [f for f in os.environ.get("QUARTO_PROJECT_OUTPUT_FILES", "report_liver_hepatitis_EN.html").split("\n") if f.endswith(".html") and os.path.exists(f)]
pat = re.compile(r'<link\b[^>]*?href="data:text/css([^"]*)"[^>]*?>', re.I)


def decode(payload):
    if ";base64," in payload:
        return base64.b64decode(payload.split(";base64,", 1)[1]).decode("utf-8")
    if "," in payload:
        return urllib.parse.unquote(payload.split(",", 1)[1])
    return None


for f in files:
    html = open(f, encoding="utf-8").read()
    n = [0]

    def sub(m):
        css = decode(m.group(1))
        if css is None:
            return m.group(0)
        n[0] += 1
        return "<style>\n" + css + "\n</style>"
    out = pat.sub(sub, html)
    if n[0]:
        open(f, "w", encoding="utf-8").write(out)
    print(f"inline_css: {n[0]} stylesheet link(s) inlined in {f}")
