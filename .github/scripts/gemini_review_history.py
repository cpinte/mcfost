"""Previous Gemini reviews of a pull request and the replies of the maintainers.

Reads the issue comments, inline review comments and review bodies of the pull request (JSON
objects, one per line, from `gh api --paginate --jq '.[]'`) in RUNNER_TEMP and writes:
  - RUNNER_TEMP/history.txt: the last Gemini reviews and the comments of the maintainers
    (owner, members, collaborators) in chronological order, empty if there is none;
  - last_reviewed=<sha> in GITHUB_OUTPUT: the commit of the last Gemini review, if recorded.
Only these authors are kept, so that comments from other accounts cannot steer the reviewer.
"""

import json
import os
import re

TMP = os.environ["RUNNER_TEMP"]
BOT = "github-actions[bot]"
REVIEW_HEADER = "# Code Review by Gemini ("  # successful reviews only, not "No review" comments
TRUSTED = {"OWNER", "MEMBER", "COLLABORATOR"}
MAX_REVIEWS = 3  # earlier reviews are dropped, the comments of the maintainers are kept
MAX_CHARS = 150000  # oldest entries dropped first beyond this


def load(name):
    try:
        with open(f"{TMP}/{name}.json") as f:
            return [json.loads(line) for line in f if line.strip()]
    except (OSError, ValueError) as e:
        print(f"{name}: not read ({e})")
        return []


def author(c):
    return (c.get("user") or {}).get("login", "")  # user is null for deleted accounts


# (date, kind, author, location, body)
items = []
for c in load("issue_comments"):
    body = c.get("body") or ""
    login = author(c)
    if login == BOT and body.startswith(REVIEW_HEADER):
        items.append((c["created_at"], "review", login, "", body))
    elif c.get("author_association") in TRUSTED:
        items.append((c["created_at"], "comment", login, "", body))
for c in load("review_comments"):
    if c.get("author_association") in TRUSTED:
        line = c.get("line") or c.get("original_line")
        items.append((c["created_at"], "comment", author(c), f"{c.get('path')}:{line}",
                      c.get("body") or ""))
for r in load("reviews"):
    if r.get("author_association") in TRUSTED and r.get("submitted_at") and (r.get("body") or "").strip():
        items.append((r["submitted_at"], "comment", author(r), "", r["body"]))
items.sort(key=lambda it: it[0])

reviews = [i for i, it in enumerate(items) if it[1] == "review"]
last_reviewed = ""
if reviews:
    header = "\n".join(items[reviews[-1]][4].splitlines()[:3])  # not a SHA quoted in the review
    m = re.search(r"^<!-- reviewed-commit: ([0-9a-f]{40}) -->$", header, re.MULTILINE)
    if m:
        last_reviewed = m.group(1)
dropped = set(reviews[:-MAX_REVIEWS])
items = [it for i, it in enumerate(items) if i not in dropped]

entries = []
for date, kind, login, where, body in items:
    who = "Previous automated review" if kind == "review" else f"Comment by maintainer {login}"
    if where:
        who += f" on {where}"
    entries.append(f"===== {who}, {date} =====\n{body.strip()}\n")
while entries and sum(len(e) for e in entries) > MAX_CHARS:
    entries.pop(0)

with open(f"{TMP}/history.txt", "w") as f:
    f.write("\n".join(entries))
with open(os.environ["GITHUB_OUTPUT"], "a") as f:
    f.write(f"last_reviewed={last_reviewed}\n")
print(f"{len(entries)} entries ({len(reviews)} previous reviews, {len(dropped)} dropped), "
      f"last reviewed commit: {last_reviewed or 'none'}")
