#!/usr/bin/env python3
"""Generate class-of-2027-scholarships-timeline.html from canvas awards TSX."""

from __future__ import annotations

import json
import re
from datetime import datetime, timedelta
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CANVAS = Path(
    "/Users/kho/.cursor/projects/Users-kho-Library-CloudStorage-OneDrive-Illumina-Inc-Documents-GitHubVisualStudio-Kentalot-ReRe-Fencer/canvases/class-of-2027-scholarships.canvas.tsx"
)
OUT = ROOT / "class-of-2027-scholarships-timeline.html"
EXCLUDE_GROUPS = {"Closed / skip"}
EXCLUDE_IDS = {"smart-owl"}
TODAY = "2026-12-16"

# req_score: lower = fewer hoops. Overrides detail parsing.
ENRICH: dict[str, dict] = {
    "equitable": {"y1": 5000, "req": 28, "tags": ["need-based", "2 essays", "transcript"], "blurb": "Community leadership scholarship with renewable merit awards; financial need required.", "cat": "need"},
    "michelson": {"y1": 1000, "req": 12, "tags": ["CSF", "essay", "local"], "blurb": "CSF member essay on volunteer service; one-time award.", "cat": "local"},
    "ronranglee": {"y1": 2000, "req": 14, "tags": ["essay"], "blurb": "Literary close-reading essay on a chosen paragraph; five winners.", "cat": "national"},
    "kyoto": {"y1": 10000, "req": 16, "tags": ["essay", "local", "SDF"], "blurb": "San Diego County service + academics; laureate essay; top tier may require gala presentation.", "cat": "local"},
    "unigo-10k": {"y1": 10000, "req": 8, "tags": ["quick", "short essay"], "blurb": "Unigo contest — ≤250 words on smart vs funny vs rich.", "cat": "quick"},
    "unigo-top-ten": {"y1": 1500, "req": 8, "tags": ["quick", "short essay"], "blurb": "Unigo — top ten reasons you deserve the award (≤250 words).", "cat": "quick"},
    "courage": {"y1": 1000, "req": 6, "tags": ["quick", "short essay"], "blurb": "Monthly U.S. citizen award; short written response.", "cat": "quick"},
    "tanabe": {"y1": 1000, "req": 6, "tags": ["quick", "short essay"], "blurb": "≤250-word personal statement for high school seniors.", "cat": "quick"},
    "too-cool": {"y1": 1000, "req": 2, "tags": ["quick", "0 essay"], "blurb": "Quarterly no-essay drawing for students planning full-time study.", "cat": "quick"},
    "around-corner": {"y1": 1000, "req": 6, "tags": ["quick"], "blurb": "College-prep checklist prompt; two deadlines per year.", "cat": "quick"},
    "sallie": {"y1": 2000, "req": 2, "tags": ["quick", "0 essay"], "blurb": "No-essay sweepstakes for U.S. residents 16+ planning college.", "cat": "quick"},
    "afsa": {"y1": 1000, "req": 2, "tags": ["quick", "0 essay"], "blurb": "Fire-sprinkler quiz contest + random drawing; no GPA gate.", "cat": "quick"},
    "taco-bell": {"y1": 10000, "req": 18, "tags": ["semi-need-based", "video or essay"], "blurb": "Passion and impact story; need is scored but not required at entry.", "cat": "need"},
    "reagan": {"y1": 10000, "req": 32, "tags": ["semi-need-based", "essay", "transcript"], "blurb": "Leadership and service; semifinalists submit financial documentation.", "cat": "need"},
    "diller": {"y1": 36000, "req": 22, "tags": ["essay", "Jewish", "service"], "blurb": "Jewish teen leading a U.S. service project; nomination optional.", "cat": "national"},
    "panhellenic": {"y1": 2000, "req": 14, "tags": ["essay", "local", "female"], "blurb": "San Diego County women attending NPC-chapter universities (USC qualifies).", "cat": "local"},
    "expo": {"y1": 1500, "req": 10, "tags": ["essay", "local"], "blurb": "Black College Expo essay on why college matters; confirm USC payout.", "cat": "local"},
    "deca": {"y1": 2000, "req": 20, "tags": ["DECA", "transcript", "3 recs"], "blurb": "DECA member only; donor-specific business scholarships.", "cat": "national"},
    "jfk": {"y1": 10000, "req": 16, "tags": ["essay", "counselor"], "blurb": "Political courage essay contest with sources and nominating teacher.", "cat": "national"},
    "jrf": {"y1": 8750, "req": 38, "tags": ["need-based", "3 essays", "CSS", "SAT", "transcript"], "blurb": "Four-year leadership award; need, SAT/ACT and CSS Profile required.", "cat": "need"},
    "apia": {"y1": 20000, "req": 24, "tags": ["need-based", "essay"], "blurb": "High financial need for U.S. college; Asian heritage not required.", "cat": "need"},
    "dfa": {"y1": 1500, "req": 14, "tags": ["essay", "dairy/ag"], "blurb": "Dairy/food/ag career interest; verify sponsor amount.", "cat": "national"},
    "sdf": {"y1": 3000, "req": 26, "tags": ["semi-need-based", "essay", "local", "FAFSA docs"], "blurb": "SDF common app — merit funds (Gandhi, EVOTEK, Lopez); still collects aid docs.", "cat": "local"},
    "yoc": {"y1": 10000, "req": 12, "tags": ["golf", "essay", "internship"], "blurb": "Youth on Course member; $10k plus paid Pebble/Pinehurst internship.", "cat": "golf"},
    "dinah": {"y1": 2500, "req": 16, "tags": ["golf", "no collegiate golf", "essay"], "blurb": "LPGA award if NOT playing college golf; promotes women's golf.", "cat": "golf"},
    "marilynn": {"y1": 5000, "req": 14, "tags": ["golf", "collegiate golf", "essay"], "blurb": "LPGA for women who WILL play collegiate golf in the U.S.", "cat": "golf"},
    "meekins": {"y1": 5000, "req": 28, "tags": ["golf", "need-based", "collegiate golf"], "blurb": "LPGA minority + need + signed college golf commitment.", "cat": "golf"},
    "one-for-two": {"y1": 15000, "req": 22, "tags": ["essay", "pledge"], "blurb": "Tuition pledge with retreat and lifetime pay-it-forward obligation.", "cat": "national"},
    "salute": {"y1": 1500, "req": 22, "tags": ["semi-need-based", "essay", "local", "mail-in"], "blurb": "County packet with essays; judges weigh need with merit and service.", "cat": "local"},
    "fowler": {"y1": 7500, "req": 30, "tags": ["need-based", "golf", "local", "nomination"], "blurb": "County athlete facing obstacles; coach/counselor nomination required.", "cat": "golf"},
    "cif": {"y1": 1500, "req": 18, "tags": ["golf", "athlete", "essay", "SAT", "principal"], "blurb": "Scholar-athlete; section winner may advance to $10k state pool.", "cat": "golf"},
    "seymour": {"y1": 2000, "req": 20, "tags": ["CSF", "nomination", "interview"], "blurb": "CSF adviser nomination to regionals; finalist interview in Santa Ana.", "cat": "local"},
    "unigo-sweet": {"y1": 1500, "req": 8, "tags": ["quick", "short essay"], "blurb": "Unigo — gift that mattered (≤250 words).", "cat": "quick"},
    "wwg": {"y1": 5000, "req": 32, "tags": ["golf", "need-based", "essay", "FAFSA"], "blurb": "Women's Western Golf; need docs and counselor packet.", "cat": "golf"},
    "uspaacc": {"y1": 5000, "req": 30, "tags": ["need-based", "essay", "tax docs"], "blurb": "Leadership and service with financial need documentation.", "cat": "need"},
    "apaa": {"y1": 3000, "req": 16, "tags": ["USC", "essay", "2 recs"], "blurb": "USC APAA merit for incoming Trojans; community advocacy helps.", "cat": "usc"},
    "mvhs": {"y1": 2000, "req": 14, "tags": ["local", "MVHS"], "blurb": "Timberwolves Foundation — two general senior awards at MVHS.", "cat": "local"},
    "dragon": {"y1": 5000, "req": 24, "tags": ["need-based", "essay", "STEM/business"], "blurb": "Women in business/STEM; low-income guideline or need essay.", "cat": "national"},
    "apcf-banks": {"y1": 2500, "req": 26, "tags": ["need-based", "local", "APCF"], "blurb": "APCF common app — Cathay Bank / SBI tracks with income gates.", "cat": "local"},
    "matt-fong": {"y1": 5000, "req": 18, "tags": ["essay", "2 recs", "public finance"], "blurb": "Asian American business majors toward public finance or advocacy.", "cat": "national"},
    "outpost": {"y1": 2000, "req": 14, "tags": ["golf industry", "essay"], "blurb": "Golf-industry career path; playing golf alone is insufficient.", "cat": "golf"},
    "topping": {"y1": 5500, "req": 28, "tags": ["USC", "need-based", "essay"], "blurb": "USC need-based service award; renewable with obligations.", "cat": "usc"},
    "mvhs-committee": {"y1": 2000, "req": 16, "tags": ["local", "MVHS", "essay"], "blurb": "One MVHS form matching several local awards; no edits after submit.", "cat": "local"},
    "jci": {"y1": 2500, "req": 18, "tags": ["mail-in", "transcript", "3 recs"], "blurb": "California JCI Senate merit mail packet; 3.75+ GPA for USC Year 1.", "cat": "national"},
    "pta": {"y1": 1000, "req": 16, "tags": ["PTA member", "2 recs", "essay"], "blurb": "California PTA volunteer service; requires active MVHS PTA membership.", "cat": "local"},
    "bonsall": {"y1": 1500, "req": 14, "tags": ["local", "essay", "address gate"], "blurb": "Bonsall Woman's Club — home must fall in Bonsall community boundaries.", "cat": "local"},
    "caeop": {"y1": 1000, "req": 20, "tags": ["semi-need-based", "essay"], "blurb": "Business or education major; need is 30% of score.", "cat": "need"},
    "peo-california": {"y1": 1500, "req": 24, "tags": ["need-based", "female"], "blurb": "P.E.O. California; mandatory financial information.", "cat": "need"},
    "delta-theta": {"y1": 1600, "req": 18, "tags": ["need-based", "mail-in"], "blurb": "Sorority chapter submission; demonstrated need required.", "cat": "need"},
    "jacl": {"y1": 3000, "req": 16, "tags": ["JACL member", "essay"], "blurb": "JACL entering-freshman merit; any ethnicity with active membership.", "cat": "national"},
    "usc-national-merit": {"y1": 20000, "req": 4, "tags": ["USC", "National Merit", "0 essay"], "blurb": "USC National Merit Finalist stipend if USC is first choice by May 31.", "cat": "usc"},
}


def parse_awards(tsx: str) -> list[dict]:
    block = re.search(r"const awards: Award\[\] = \[(.*)\];\s*\n// In worksheet", tsx, re.S)
    if not block:
        raise SystemExit("Could not find awards array in canvas TSX")
    raw = block.group(1)
    items: list[dict] = []
    for chunk in re.finditer(
        r"\{\s*id:\s*\"([^\"]+)\".*?name:\s*\"([^\"]+)\".*?group:\s*\"([^\"]+)\"(.*?)\}",
        raw,
        re.S,
    ):
        tail = chunk.group(4)
        due_m = re.search(r'due:\s*"([^"]+)"', tail)
        amount_m = re.search(r'amount:\s*"([^"]+)"', tail)
        url_m = re.search(r'url:\s*"([^"]+)"', tail)
        detail_m = re.search(r'detail:\s*"([^"]*)"', tail)
        items.append(
            {
                "id": chunk.group(1),
                "name": chunk.group(2),
                "group": chunk.group(3),
                "due": due_m.group(1) if due_m else None,
                "amount": amount_m.group(1) if amount_m else None,
                "url": url_m.group(1) if url_m else None,
                "detail": detail_m.group(1) if detail_m else "",
            }
        )
    return items


def y1_display(award: dict, meta: dict) -> str:
    if "y1_label" in meta:
        return meta["y1_label"]
    if award.get("amount"):
        return award["amount"].split("·")[0].strip()
    y1 = meta.get("y1", 0)
    if y1 >= 1000:
        return f"${y1:,}"
    return "See sponsor"


def mermaid_safe(text: str, max_len: int | None = 52) -> str:
    t = re.sub(r"[^\w\s\-$]", "", text)
    t = re.sub(r"\s+", " ", t).strip()
    if max_len is not None and len(t) > max_len:
        t = t[: max_len - 1] + "…"
    return t


def gantt_task_label(text: str) -> str:
    """Full label for gantt rows; colon would break Mermaid syntax."""
    return re.sub(r"\s+", " ", text.replace(":", " - ")).strip()


def gantt_left_padding(entries: list[dict]) -> int:
    if not entries:
        return 320
    longest = 0
    for e in entries:
        y1s = y1_gantt_suffix(e)
        label = gantt_task_label(f"{mermaid_safe(e['name'], max_len=None)} {y1s}")
        longest = max(longest, len(label))
    return max(320, min(720, int(longest * 6.8) + 48))


def normalize_essay_tags(tags: list[str], needs_single_essay: bool) -> list[str]:
    """Normalize essay tags; add 1 essay when a standard essay is required."""
    out: list[str] = []
    essay_count: int | None = None
    for t in tags:
        if t == "essay":
            continue
        if re.fullmatch(r"\d+ essays?", t):
            essay_count = int(t.split()[0])
        out.append(t)
    if essay_count is not None:
        if essay_count >= 3:
            out = [x for x in out if not re.fullmatch(r"\d+ essays?", x)]
            out.append(f"{essay_count} essays")
        elif essay_count == 2:
            out = [x for x in out if not re.fullmatch(r"\d+ essays?", x)]
            out.append("2 essays")
        elif essay_count == 1 and "1 essay" not in out:
            out.append("1 essay")
    joined = " ".join(out).lower()
    no_essay = "0 essay" in out or "no essay" in joined
    if no_essay:
        return out
    if "1 essay" in out or re.search(r"\d+ essays", " ".join(out)):
        return out
    if "video or essay" in out:
        return out
    if needs_single_essay or "short essay" in out:
        out.append("1 essay")
    return out


def month_section(due: str) -> str:
    d = datetime.strptime(due, "%Y-%m-%d")
    return d.strftime("%b %Y")


def due_milestone_label(due: str) -> str:
    """Match fall-2027-app-timelines.html: day + abbreviated month (e.g. 22 Dec)."""
    d = datetime.strptime(due, "%Y-%m-%d")
    return f"{d.day} {d.strftime('%b')}"


def y1_gantt_suffix(entry: dict) -> str:
    n = entry.get("y1_sort") or 0
    if n >= 1_000_000:
        return f"${n // 1_000_000}M"
    if n >= 1000:
        if n % 1000 == 0:
            return f"${n // 1000}k"
        whole = n / 1000
        text = f"{whole:.1f}".rstrip("0").rstrip(".")
        return f"${text}k"
    if n:
        return f"${n}"
    label = entry.get("y1_label") or "Y1 TBD"
    return mermaid_safe(label, max_len=14)


def is_golf_entry(entry: dict) -> bool:
    if entry.get("cat") == "golf":
        return True
    tags = " ".join(entry.get("tags") or []).lower()
    return "golf" in tags


def is_need_entry(entry: dict) -> bool:
    if is_golf_entry(entry):
        return False
    if entry.get("group") == "Need / mixed":
        return True
    if entry.get("cat") == "need":
        return True
    tags = entry.get("tags") or []
    return any(t in tags for t in ("need-based", "semi-need-based"))


def split_tiers(entries: list[dict]) -> tuple[list[dict], list[dict], list[dict]]:
    main: list[dict] = []
    need: list[dict] = []
    golf: list[dict] = []
    for e in entries:
        if is_golf_entry(e):
            golf.append(e)
        elif is_need_entry(e):
            need.append(e)
        else:
            main.append(e)
    return main, need, golf


def build_entries(awards: list[dict]) -> list[dict]:
    out: list[dict] = []
    for a in awards:
        if not a["due"] or a["group"] in EXCLUDE_GROUPS or a["id"] in EXCLUDE_IDS:
            continue
        meta = ENRICH.get(a["id"], {})
        y1 = meta.get("y1", 0)
        if not y1 and a.get("amount"):
            nums = [int(x.replace(",", "")) for x in re.findall(r"\$([\d,]+)", a["amount"])]
            if nums:
                if "year" in (a["amount"] or "").lower() or "/year" in (a["amount"] or "").lower():
                    y1 = nums[0]
                elif "four" in (a["amount"] or "").lower():
                    y1 = max(nums) // 4
                else:
                    y1 = max(nums)
        req = meta.get("req", 15)
        tags = list(meta.get("tags", []))
        needs_single_essay = not tags or "essay" in tags
        if not tags:
            tags = ["essay"]
        if a["group"] == "Need / mixed" and "need-based" not in tags and "semi-need-based" not in tags:
            tags.append("semi-need-based")
        tags = normalize_essay_tags(tags, needs_single_essay)
        blurb = meta.get("blurb", a["detail"][:200] + ("…" if len(a["detail"]) > 200 else ""))
        cat = meta.get("cat", "national")
        due = a["due"]
        start = (datetime.strptime(due, "%Y-%m-%d") - timedelta(days=21)).strftime("%Y-%m-%d")
        out.append(
            {
                **a,
                "y1_sort": y1,
                "y1_label": y1_display(a, meta),
                "req": req,
                "tags": tags,
                "blurb": blurb,
                "cat": cat,
                "window_start": start,
            }
        )
    out.sort(key=lambda x: (x["due"], -x["y1_sort"], x["req"], x["name"]))
    return out


def gantt_mermaid(entries: list[dict], chart_title: str) -> str:
    if not entries:
        return (
            "gantt\n    title " + chart_title + "\n    dateFormat YYYY-MM-DD\n"
            "    section —\n    No dated awards in this tier    :done, empty, 2026-12-16, 2026-12-17"
        )
    left_pad = gantt_left_padding(entries)
    lines = [
        "%%{init: {'gantt': {'useMaxWidth': false, 'barHeight': 24, 'barGap': 6, 'topPadding': 80, "
        f"'leftPadding': {left_pad}, 'rightPadding': 180, 'gridLineStartPadding': {left_pad}, "
        "'fontSize': 11, 'sectionFontSize': 11, 'axisFormat': '%b %Y', "
        "'todayMarker': {'stroke': '#ef4444', 'stroke-width': 3, 'opacity': 1}}}}%%",
        "gantt",
        f"    title {chart_title}",
        "    dateFormat YYYY-MM-DD",
        "    todayMarker stroke-width:3px,stroke:#ef4444,opacity:1",
        "",
    ]
    current_section = None
    for e in entries:
        sec = month_section(e["due"])
        if sec != current_section:
            lines.append(f"    section {sec}")
            current_section = sec
        tid = re.sub(r"[^a-z0-9_]", "_", e["id"])[:40]
        y1s = y1_gantt_suffix(e)
        ms_label = due_milestone_label(e["due"])
        win = f"win_{tid}"
        ms = f"m_{tid}"
        bar_text = gantt_task_label(f"{mermaid_safe(e['name'], max_len=None)} {y1s}")
        lines.append(f"    {bar_text}              :active, {win}, {e['window_start']}, {e['due']}")
        lines.append(f"    {ms_label}                              :milestone, {ms}, {e['due']}, 1d")
    return "\n".join(lines)


def entries_to_checklist_json(entries: list[dict]) -> list[dict]:
    return [
        {
            "id": e["id"],
            "date": e["due"],
            "title": e["name"],
            "y1": e["y1_label"],
            "blurb": e["blurb"],
            "url": e["url"] or "",
            "tags": e["tags"],
            "cat": e["cat"],
            "timing": e.get("timing") or "",
        }
        for e in entries
    ]


def html_escape(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;").replace('"', "&quot;")


def tag_class(tag: str) -> str:
    if tag in ("0 essay", "quick"):
        return "open"
    if "need" in tag:
        return "rolling"
    if tag in ("golf", "USC", "local", "MVHS"):
        return "scholarship"
    if tag == "deadline":
        return "deadline"
    return "info"


def tier_block(
    tier_id: str,
    heading: str,
    hint: str,
    count: int,
    gantt_src: str,
    checklist_items: list[dict],
) -> str:
    gantt_esc = html_escape(gantt_src)
    return f"""
  <h2>{heading}</h2>
  <p class="hint">{hint} ({count} awards)</p>
  <div class="card">
    <div class="chart-scroll">
      <div class="chart-inner">
        <pre class="mermaid" id="chart-{tier_id}">
{gantt_esc}
        </pre>
      </div>
    </div>
    <div class="legend">
      <span><i class="swatch active"></i> Planning bar (name + Year 1 $)</span>
      <span><i class="swatch milestone"></i> Deadline (day + month)</span>
      <span><span class="today-line-sample"></span> Today</span>
    </div>
  </div>
  <div class="card">
    <div class="checklist-toolbar">
      <span id="checklist-progress-{tier_id}"></span>
    </div>
    <ul class="checklist" id="checklist-{tier_id}" data-tier="{tier_id}"></ul>
  </div>
"""


def generate_html(main: list[dict], need: list[dict], golf: list[dict]) -> str:
    tiers = [
        (
            "main",
            "Timeline — merit focus (main)",
            "Blue bar labels end with first-year $. Gold diamonds show deadline as <strong>day + month</strong> (e.g. 22 Dec).",
            main,
            "Merit-first — deadline order",
        ),
        (
            "need",
            "Timeline — need-based or mixed scoring",
            "Financial need required or scored in selection. Same sort and label rules as above.",
            need,
            "Need / mixed scoring — deadline order",
        ),
        (
            "golf",
            "Timeline — golf-related",
            "Varsity golf, LPGA, Youth on Course, scholar-athlete, and similar. Same sort and label rules.",
            golf,
            "Golf-related — deadline order",
        ),
    ]
    body_tiers = ""
    checklist_by_tier: dict[str, list] = {}
    for tid, heading, hint, entries, chart_title in tiers:
        body_tiers += tier_block(
            tid,
            heading,
            hint,
            len(entries),
            gantt_mermaid(entries, chart_title),
            entries_to_checklist_json(entries),
        )
        checklist_by_tier[tid] = entries_to_checklist_json(entries)
    checklist_json = json.dumps(checklist_by_tier)
    total = len(main) + len(need) + len(golf)
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1.0" />
  <title>Class of 2027 — Scholarship deadlines</title>
  <script src="https://cdn.jsdelivr.net/npm/mermaid@11/dist/mermaid.min.js"></script>
  <style>
    :root {{
      --bg: #0f1117; --card: #1a1d27; --text: #e4e4e7; --muted: #a1a1aa;
      --accent: #599ce7; --warn: #f59e0b; --today: #ef4444; --border: #2e3340; --past: #52525b;
    }}
    * {{ box-sizing: border-box; }}
    body {{ font-family: system-ui, -apple-system, sans-serif; background: var(--bg); color: var(--text); margin: 0; padding: 24px 24px 64px; line-height: 1.5; min-width: 320px; }}
    h1 {{ font-size: 1.5rem; margin: 0 0 8px; }}
    h2 {{ font-size: 1.1rem; margin: 36px 0 8px; color: var(--accent); }}
    p {{ color: var(--muted); max-width: 960px; }}
    a {{ color: var(--accent); }}
    .today-banner {{ display: flex; flex-wrap: wrap; align-items: center; gap: 12px 20px; background: #2a1515; border: 1px solid var(--today); border-radius: 8px; padding: 12px 16px; margin: 16px 0 16px; max-width: 960px; }}
    .today-banner strong {{ color: #fca5a5; }}
    .today-line-sample {{ display: inline-block; width: 3px; height: 18px; background: var(--today); border-radius: 1px; vertical-align: middle; margin-right: 6px; }}
    #today-label {{ color: var(--text); font-size: 0.95rem; }}
    #today-updated {{ color: var(--muted); font-size: 0.8rem; }}
    .banner {{ background: #1e2a3b; border: 1px solid var(--accent); border-radius: 8px; padding: 12px 16px; margin: 0 0 24px; color: #bfdbfe; max-width: 960px; }}
    .card {{ background: var(--card); border: 1px solid var(--border); border-radius: 8px; padding: 20px 16px; margin-bottom: 8px; }}
    .chart-scroll {{ overflow-x: auto; padding: 8px 4px 24px; }}
    .chart-inner {{ min-width: 2200px; width: max(100%, 2200px); }}
    .chart-inner svg {{ display: block; max-width: none !important; }}
    .chart-inner svg rect.deadline-milestone {{ fill: #eab308 !important; stroke: #ca8a04 !important; stroke-width: 2px !important; }}
    .chart-inner svg .today {{ stroke: var(--today) !important; stroke-width: 3px !important; opacity: 1 !important; }}
    .chart-inner svg text.taskText,
    .chart-inner svg text.taskTextOutsideRight,
    .chart-inner svg text.taskTextOutsideLeft,
    .chart-inner svg text[id$="-text"] {{ fill: #fff !important; }}
    .hint {{ font-size: 0.8rem; color: var(--muted); margin: 0 0 16px; }}
    .legend {{ display: flex; flex-wrap: wrap; gap: 16px 24px; font-size: 0.85rem; color: var(--muted); margin-top: 12px; }}
    .legend span {{ display: flex; align-items: center; gap: 8px; }}
    .swatch {{ width: 28px; height: 12px; border-radius: 3px; display: inline-block; }}
    .swatch.active {{ background: #2563eb; }}
    .swatch.milestone {{ background: #eab308; width: 12px; height: 12px; transform: rotate(45deg); border-radius: 1px; }}
    .checklist-toolbar {{ display: flex; flex-wrap: wrap; gap: 12px; align-items: center; margin-bottom: 12px; }}
    .checklist-toolbar button {{ background: var(--border); color: var(--text); border: none; border-radius: 6px; padding: 8px 14px; font-size: 0.85rem; cursor: pointer; }}
    .cat-legend {{ display: flex; flex-wrap: wrap; gap: 10px 16px; padding: 12px 14px; margin-bottom: 16px; background: #12141c; border-radius: 8px; border: 1px solid var(--border); font-size: 0.8rem; }}
    .cat-legend-title {{ width: 100%; color: var(--muted); font-size: 0.75rem; text-transform: uppercase; letter-spacing: 0.05em; }}
    .checklist {{ list-style: none; margin: 0; padding: 0; }}
    .checklist li {{ display: grid; grid-template-columns: 28px 1fr; gap: 4px 12px; padding: 12px 12px 12px 16px; border-bottom: 1px solid var(--border); border-left: 4px solid transparent; align-items: start; }}
    .checklist li.past {{ opacity: 0.5; }}
    .checklist li.done-item .item-title {{ text-decoration: line-through; color: var(--past); }}
    .checklist li.cat-local {{ border-left-color: #10b981; background: rgba(16,185,129,0.07); }}
    .checklist li.cat-golf {{ border-left-color: #14b8a6; background: rgba(20,184,166,0.07); }}
    .checklist li.cat-usc {{ border-left-color: #cb0200; background: rgba(203,2,0,0.07); }}
    .checklist li.cat-quick {{ border-left-color: #a855f7; background: rgba(168,85,247,0.07); }}
    .checklist li.cat-need {{ border-left-color: #f59e0b; background: rgba(245,158,11,0.07); }}
    .checklist li.cat-national {{ border-left-color: #3b82f6; background: rgba(59,130,246,0.07); }}
    .checklist input[type="checkbox"] {{ width: 18px; height: 18px; margin-top: 2px; cursor: pointer; accent-color: var(--accent); }}
    .item-title {{ color: var(--text); font-weight: 500; }}
    .item-meta {{ grid-column: 2; font-size: 0.82rem; color: var(--muted); }}
    .tag-row {{ margin-bottom: 4px; display: flex; flex-wrap: wrap; gap: 5px; align-items: center; }}
    .tag {{ display: inline-block; font-size: 0.72rem; font-weight: 600; text-transform: uppercase; letter-spacing: 0.03em; padding: 2px 7px; border-radius: 4px; }}
    .tag.info {{ background: #1e3a5f; color: #93c5fd; }}
    .tag.open {{ background: #14532d; color: #86efac; }}
    .tag.deadline {{ background: #450a0a; color: #fca5a5; }}
    .tag.rolling {{ background: #4c0519; color: #fda4af; }}
    .tag.scholarship {{ background: #854d0e; color: #fef08a; }}
    .tag.kw {{ text-transform: none; letter-spacing: 0; font-weight: 600; background: #27272a; color: #d4d4d8; }}
    .y1-badge {{ font-size: 0.85rem; color: #fef08a; font-weight: 700; }}
  </style>
</head>
<body>
  <h1>Class of 2027 — Scholarship deadlines</h1>
  <p>Mission Vista · USC World Bachelor in Business (Year 1 U.S.) · Sorted by deadline, then highest first-year award, then lightest paperwork.</p>

  <div class="today-banner">
    <span><span class="today-line-sample"></span><strong>Red line</strong> = today</span>
    <span id="today-label"></span>
    <span id="today-updated"></span>
  </div>

  <div class="banner">
    <strong>Three tiers:</strong> main merit list first, then need-based / mixed scoring, then golf. Sort within each tier: deadline → higher first-year $ → fewer requirements. {total} dated awards total (ScholarshipOwl removed; watchlist / closed omitted).
  </div>

  <p class="hint">Checklist under each chart: first-year $, keyword tags, <strong>Apply link →</strong>. Progress saves across all tiers.</p>
  <div class="checklist-toolbar" style="margin-bottom:16px">
    <span id="checklist-progress-all"></span>
    <button type="button" id="btn-clear-done">Clear all completed</button>
  </div>
  <div class="cat-legend">
    <div class="cat-legend-title">Row colors — local · golf · USC · quick · need/mixed · national</div>
  </div>
{body_tiers}

  <script>
    const STORAGE_KEY = "class2027-scholarships-checklist-v2";
    const CHECKLIST_BY_TIER = {checklist_json};
    const TIER_IDS = ["main", "need", "golf"];

    function parseDate(str) {{
      const [y, m, d] = str.split("-").map(Number);
      return new Date(y, m - 1, d);
    }}

    function formatDate(str) {{
      return parseDate(str).toLocaleDateString(undefined, {{
        weekday: "short", year: "numeric", month: "short", day: "numeric",
      }});
    }}

    function loadState() {{
      try {{ return JSON.parse(localStorage.getItem(STORAGE_KEY) || "{{}}"); }}
      catch {{ return {{}}; }}
    }}

    function saveState(state) {{ localStorage.setItem(STORAGE_KEY, JSON.stringify(state)); }}

    function isPast(dateStr) {{
      const today = new Date(); today.setHours(0, 0, 0, 0);
      return parseDate(dateStr) < today;
    }}

    function buildChecklistTier(tierId) {{
      const ul = document.getElementById("checklist-" + tierId);
      const items = CHECKLIST_BY_TIER[tierId] || [];
      const state = loadState();
      let tierDone = 0;
      ul.innerHTML = "";
      items.forEach((item) => {{
        const checked = !!state[item.id];
        if (checked) tierDone++;
        const li = document.createElement("li");
        li.className = "cat-" + (item.cat || "national");
        if (isPast(item.date)) li.classList.add("past");
        if (checked) li.classList.add("done-item");
        const tagHtml = item.tags.map(t => `<span class="tag kw">${{t}}</span>`).join("");
        const apply = item.url
          ? ` · <a href="${{item.url}}" target="_blank" rel="noopener">Apply link →</a>`
          : "";
        const cbId = tierId + "-" + item.id;
        li.innerHTML = `
          <input type="checkbox" id="${{cbId}}" ${{checked ? "checked" : ""}} aria-label="${{item.title}}" />
          <div>
            <div class="tag-row">${{tagHtml}}</div>
            <div class="item-title">${{item.title}} · <span class="y1-badge">Year 1: ${{item.y1}}</span></div>
            <div class="item-meta"><strong>${{formatDate(item.date)}}</strong> · ${{item.blurb}}${{apply}}</div>
          </div>`;
        li.querySelector("input").addEventListener("change", (e) => {{
          const s = loadState();
          if (e.target.checked) s[item.id] = true; else delete s[item.id];
          saveState(s);
          buildAllChecklists();
        }});
        ul.appendChild(li);
      }});
      const prog = document.getElementById("checklist-progress-" + tierId);
      if (prog) prog.textContent = items.length ? `${{tierDone}} of ${{items.length}} in this tier` : "";
      return {{ total: items.length, done: tierDone }};
    }}

    function buildAllChecklists() {{
      let total = 0, done = 0;
      TIER_IDS.forEach((tierId) => {{
        const r = buildChecklistTier(tierId);
        total += r.total;
        done += r.done;
      }});
      document.getElementById("checklist-progress-all").textContent = `${{done}} of ${{total}} completed (all tiers)`;
    }}

    document.getElementById("btn-clear-done").addEventListener("click", () => {{
      if (confirm("Clear all checked items in every tier?")) {{ localStorage.removeItem(STORAGE_KEY); buildAllChecklists(); }}
    }});

    mermaid.initialize({{
      startOnLoad: false, theme: "dark", securityLevel: "loose",
      themeVariables: {{ taskTextColor: "#ffffff", taskTextDarkColor: "#ffffff", taskTextLightColor: "#ffffff" }},
      gantt: {{
        useMaxWidth: false, titleTopMargin: 28, barHeight: 24, barGap: 6,
        topPadding: 80, leftPadding: 480, rightPadding: 180, gridLineStartPadding: 480,
        fontSize: 11, sectionFontSize: 11, axisFormat: "%b %Y", tickInterval: "1month",
        todayMarker: {{ stroke: "#ef4444", "stroke-width": 3, opacity: 1 }},
      }},
    }});

    function updateTodayLabel() {{
      document.getElementById("today-label").textContent = "Today: " + new Date().toLocaleDateString(undefined, {{ weekday: "long", year: "numeric", month: "long", day: "numeric" }});
      document.getElementById("today-updated").textContent = "Chart rendered at " + new Date().toLocaleTimeString(undefined, {{ hour: "numeric", minute: "2-digit" }});
    }}

    function colorGanttMilestones(svg) {{
      if (!svg) return;
      svg.querySelectorAll("rect").forEach((el) => {{
        const cls = el.getAttribute("class") || "";
        if (!cls.includes("milestone")) return;
        el.classList.add("deadline-milestone");
        el.setAttribute("fill", "#eab308");
        el.setAttribute("stroke", "#ca8a04");
      }});
    }}

    function fixMilestoneLabels(svg) {{
      if (!svg) return;
      svg.querySelectorAll("rect.milestone").forEach((rect) => {{
        const text = svg.querySelector(`#${{CSS.escape(rect.id)}}-text`);
        if (!text) return;
        const rectX = parseFloat(rect.getAttribute("x") || "0");
        const rectW = parseFloat(rect.getAttribute("width") || "0");
        const textX = parseFloat(text.getAttribute("x") || "0");
        const diamondRight = rectX + rectW;
        if (textX < rectX - 1) text.setAttribute("x", String(diamondRight + 5));
      }});
    }}

    async function renderCharts() {{
      const nodes = [...document.querySelectorAll("pre.mermaid")];
      for (const node of nodes) {{
        node.removeAttribute("data-processed");
        node.textContent = node.textContent.trim();
      }}
      await mermaid.run({{ nodes }});
      document.querySelectorAll(".chart-inner svg").forEach((svg) => {{
        colorGanttMilestones(svg);
        fixMilestoneLabels(svg);
      }});
      updateTodayLabel();
    }}

    buildAllChecklists();
    renderCharts();
  </script>
</body>
</html>
"""


def main() -> None:
    tsx = CANVAS.read_text(encoding="utf-8")
    awards = parse_awards(tsx)
    entries = build_entries(awards)
    main_tier, need_tier, golf_tier = split_tiers(entries)
    html = generate_html(main_tier, need_tier, golf_tier)
    OUT.write_text(html, encoding="utf-8")
    print(
        f"Wrote {OUT} — main {len(main_tier)}, need {len(need_tier)}, golf {len(golf_tier)} "
        f"({len(entries)} total)"
    )


if __name__ == "__main__":
    main()