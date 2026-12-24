"""Upload one or more files to a GitHub Release -- gh-CLI-free.

Mirror of tools/download_release_asset.py for the WRITE side: replaces
`gh release upload <tag> <file>... --clobber`.

Requires a token with `contents: write` scope. It uses the same local
discovery order as tools/gh_api.py: `GH_TOKEN`, `GITHUB_TOKEN`,
`~/.radia/gh_token`, then `gh auth token` (GitHub CLI browser login).
The workflow uses ${{ secrets.GITHUB_TOKEN }} as usual.

A missing token, release or file is an error. Creating a release needs its
title and the CHANGELOG.md section that becomes its text.

Usage:
    python tools/upload_release_asset.py \
        --repo ksugahar/Radia \
        --tag  binaries \
        src/radia/foo.pyd src/radia/bar.pyd

Exit codes:
    0  every file was uploaded
    1  nothing or only part of the files was uploaded
"""
from __future__ import annotations
import argparse
import json
import re
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

from gh_api import token as github_token


API_BASE = "https://api.github.com"
UPLOAD_BASE = "https://uploads.github.com"
RETRYABLE_HTTP_CODES = {429, 500, 502, 503, 504}
MAX_ATTEMPTS = 6


def _urlopen_with_retry(req, *, timeout: int):
    """Open a GitHub request, retrying transient API/upload failures."""
    for attempt in range(1, MAX_ATTEMPTS + 1):
        try:
            return urllib.request.urlopen(req, timeout=timeout)
        except urllib.error.HTTPError as exc:
            retryable = exc.code in RETRYABLE_HTTP_CODES
            if not retryable or attempt == MAX_ATTEMPTS:
                raise
            reason = f"HTTP {exc.code} {exc.reason}"
        except (urllib.error.URLError, TimeoutError) as exc:
            if attempt == MAX_ATTEMPTS:
                raise
            reason = f"network error: {exc}"
        delay = min(5 * (2 ** (attempt - 1)), 30)
        print(
            f"  GitHub request attempt {attempt}/{MAX_ATTEMPTS} failed "
            f"({reason}); retrying in {delay}s"
        )
        time.sleep(delay)

    raise RuntimeError("unreachable GitHub retry state")


def _headers() -> dict[str, str]:
    token = github_token()
    if not token:
        return {}
    return {
        "Authorization": f"Bearer {token}",
        "Accept": "application/vnd.github+json",
        "X-GitHub-Api-Version": "2022-11-28",
        "User-Agent": "radia-asset-upload",
    }


def fetch_release(repo: str, tag: str) -> dict | None:
    """Return the release, or None when the tag has no release."""
    url = f"{API_BASE}/repos/{repo}/releases/tags/{tag}"
    try:
        req = urllib.request.Request(url, headers=_headers())
        with _urlopen_with_retry(req, timeout=30) as r:
            return json.load(r)
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return None
        raise


def changelog_section(text: str, version: str) -> str:
    """Return the body of the "## <version>" section of the changelog."""
    sections = re.split(r"(?m)^## +(.+?) *$", text)
    bodies = [body.strip() for heading, body in zip(sections[1::2], sections[2::2])
              if heading.split(" - ")[0] == version]
    if len(bodies) != 1 or not bodies[0]:
        raise ValueError(f"CHANGELOG.md needs one nonempty '## {version}' section, found {len(bodies)}")
    return bodies[0]


def create_release(repo: str, tag: str, title: str, notes: str) -> dict:
    """POST /repos/{repo}/releases -- gh-free `gh release create`."""
    url = f"{API_BASE}/repos/{repo}/releases"
    body = json.dumps({"tag_name": tag, "name": title, "body": notes,
                       "make_latest": "false"}).encode()
    headers = _headers()
    headers["Content-Type"] = "application/json"
    req = urllib.request.Request(url, data=body, method="POST", headers=headers)
    with _urlopen_with_retry(req, timeout=30) as r:
        return json.load(r)


def delete_asset(repo: str, asset_id: int) -> None:
    """DELETE /repos/{repo}/releases/assets/{id}."""
    url = f"{API_BASE}/repos/{repo}/releases/assets/{asset_id}"
    req = urllib.request.Request(url, method="DELETE", headers=_headers())
    try:
        with _urlopen_with_retry(req, timeout=30):
            pass
    except urllib.error.HTTPError as e:
        if e.code != 404:
            raise


def upload_asset(release: dict, file_path: Path) -> None:
    """POST file to release.upload_url, --clobber semantics."""
    name = file_path.name
    # First, delete any existing asset with the same name (the --clobber
    # part of the original gh command).
    for existing in release.get("assets", []):
        if existing["name"] == name:
            print(f"  Removing existing {name} (id={existing['id']})")
            delete_asset(release["url"].split("/repos/")[1].split("/")[0] + "/"
                            + release["url"].split("/repos/")[1].split("/")[1],
                            existing["id"])

    # GitHub upload_url has a template suffix like "{?name,label}" -- strip it.
    upload_template = release["upload_url"]
    base = upload_template.split("{")[0]
    upload_url = f"{base}?name={urllib_quote(name)}"

    body = file_path.read_bytes()
    headers = _headers()
    headers["Content-Type"] = "application/octet-stream"
    headers["Content-Length"] = str(len(body))
    req = urllib.request.Request(upload_url, data=body, method="POST",
                                    headers=headers)
    with _urlopen_with_retry(req, timeout=300) as r:
        result = json.load(r)
    print(f"  Uploaded {name}: {result.get('size')} bytes "
            f"(state={result.get('state')})")


def urllib_quote(s: str) -> str:
    """Tiny shim to avoid importing urllib.parse just for one quote."""
    import urllib.parse
    return urllib.parse.quote(s, safe="")


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--repo", required=True,
                    help="owner/repo (e.g. ksugahar/Radia)")
    p.add_argument("--tag",  required=True,
                    help="release tag name (e.g. 'binaries')")
    p.add_argument("--create-if-missing", action="store_true",
                    help="create the release (POST /releases) if the tag has "
                         "no release yet -- gh-free `gh release create`")
    p.add_argument("--title", help="title of a release created here")
    p.add_argument("--changelog-version", metavar="VERSION",
                   help="CHANGELOG.md section used as the text of a release created here")
    p.add_argument("files", nargs="+", type=Path, help="one or more files to upload")
    args = p.parse_args()
    if args.create_if_missing and not (args.title and args.changelog_version):
        p.error("--create-if-missing needs --title and --changelog-version")
    missing = [str(path) for path in args.files if not path.is_file()]
    if missing:
        print(f"::error::Missing files: {', '.join(missing)}")
        return 1
    notes = None
    if args.create_if_missing:
        changelog = Path(__file__).resolve().parents[1] / "CHANGELOG.md"
        notes = changelog_section(changelog.read_text(encoding="utf-8"), args.changelog_version)
    if not github_token():
        print("::error::No GitHub token found (GH_TOKEN/GITHUB_TOKEN, ~/.radia/gh_token, or gh auth).")
        return 1

    release = fetch_release(args.repo, args.tag)
    if release is None:
        if not args.create_if_missing:
            print(f"::error::Release '{args.tag}' on {args.repo} not found.")
            return 1
        print(f"Release '{args.tag}' not found -- creating it")
        try:
            release = create_release(args.repo, args.tag, args.title, notes)
        except urllib.error.HTTPError as e:
            print(f"::error::failed to create release '{args.tag}': {e.code} {e.reason}")
            return 1

    failed = []
    for path in args.files:
        try:
            upload_asset(release, path)
        except urllib.error.HTTPError as e:
            print(f"  HTTP {e.code} uploading {path.name}: {e.reason}")
            failed.append(path)
        except (urllib.error.URLError, TimeoutError) as e:
            print(f"  Network error uploading {path.name}: {e}")
            failed.append(path)

    if failed:
        print(f"::error::Failed to upload {len(failed)} asset(s).")
        return 1
    print("Binary upload complete.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
