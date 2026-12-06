"""Check name availability on PyPI and GitHub for the biprom rename."""
import json
import urllib.error
import urllib.request

CANDIDATES = [
    "biprom", "musabid", "bidprom", "divpair", "head2head", "twinprom",
    "prompair", "musapair", "banbid", "bidirprom", "musaprom", "banprom",
    "bidpromo", "duoprom", "musapromo", "musabp", "bidpair", "prombid",
]


def pypi_check(name):
    url = f"https://pypi.org/pypi/{name}/json"
    try:
        with urllib.request.urlopen(url, timeout=15) as r:
            info = json.load(r)["info"]
            return f"TAKEN v{info['version']} ({info.get('summary', '')[:60]})"
    except urllib.error.HTTPError as e:
        return "free" if e.code == 404 else f"HTTP {e.code}"
    except Exception as e:  # noqa: BLE001
        return f"error: {type(e).__name__}"


def github_check(name):
    url = ("https://api.github.com/search/repositories?q="
           + urllib.parse.quote(f'"{name}" in:name') + "&per_page=5")
    req = urllib.request.Request(url, headers={"Accept": "application/vnd.github+json"})
    try:
        with urllib.request.urlopen(req, timeout=20) as r:
            data = json.load(r)
        repos = [(it["full_name"], it.get("description") or "") for it in data.get("items", [])]
        if not repos:
            return "free (no exact-name repo)"
        first = repos[0]
        return f"{len(repos)} repo(s), e.g. {first[0]} -- {first[1][:50]}"
    except urllib.error.HTTPError as e:
        return f"HTTP {e.code}"
    except Exception as e:  # noqa: BLE001
        return f"error: {type(e).__name__}"


if __name__ == "__main__":
    import urllib.parse
    print(f"{'name':<12} {'PyPI':<12} GitHub")
    for name in CANDIDATES:
        p = pypi_check(name)
        g = github_check(name)
        print(f"{name:<12} {p:<12} {g}")
