"""E2: execution benchmark of the skills (see tests/e2/README.md).

    python3 tests/e2/e2.py selftest OUT --env ENV [ID ...]
    python3 tests/e2/e2.py prepare OUT --env ENV --condition skill|noskill
                           --model MODEL [--trials N] [--seed0 S] [ID ...]
    CLAUDE_CONFIG_DIR=TESTCONFIG python3 tests/e2/e2.py run OUT [--parallel K] [RUN ...]
    python3 tests/e2/e2.py grade OUT [RUN ...]
    python3 tests/e2/e2.py report OUT [OUT ...]
    python3 tests/e2/e2.py leakcheck OUT
    CLAUDE_CONFIG_DIR=TESTCONFIG python3 tests/e2/e2.py sandboxcheck OUT --env ENV [--model M]

selftest   for each task: make the inputs, put the oracle's files (and run
           its solve.jl) in the working folder, grade: must pass; the same
           for every broken/NAME: must fail. Writes OUT/selftest.md.
prepare    copies the plugin without tests/, examples/, and notes to
           OUT/plugin (skill condition only), and makes OUT/runs/ID__k/ for
           k = 1..N with work/ (the task's inputs, seed S + k), prompt.txt
           (the common preamble and prompt.md), and run.json (task, trial,
           seed, condition, model).
run        runs `claude -p` once per run folder, in work/, with the plugin
           for the skill condition and none otherwise, records the stream
           in stream.jsonl, stops at the task's wall-time limit, then grades.
grade      runs grade.jl on work/ and writes grade.json.
report     a table of pass rates per task and condition from one or more
           OUT folders, written to stdout.
sandboxcheck  one short agent run (needs the test login) that checks the
           sandbox refuses writes outside the working folder, the network,
           and reading this repository, and allows Julia and writes inside.
leakcheck  searches the skills (the copied plugin) for the reference
           numbers of the graded runs (grade.json "reference" values).

Python 3.8 standard library only. Julia runs with --project=ENV.
"""
import json
import os
import re
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
TASKS = os.path.join(HERE, "tasks")

PREAMBLE = """You are working in the folder {work}. Julia 1.11 and the JuliaQCD v1 \
packages (Gaugefields, LatticeDiracOperators, QCDMeasurements, LatticeMatrices, \
Wilsonloop, JLD2, and their dependencies) are installed in the Julia project {env}; \
run Julia as `julia --project={env}`. Do not install or update packages. The internet \
is not available. Work only in this folder and leave the files the task asks for here.

"""
DENY = "Agent Task WebFetch WebSearch Workflow CronCreate CronDelete RemoteTrigger ScheduleWakeup PushNotification Monitor mcp__*"
ALLOW = "Bash Read Write Edit Glob Grep Skill TodoWrite"


def agent_settings(work):
    """Settings for one agent run (passed with --settings).

    The shell runs in Claude Code's sandbox: writes only in the working
    folder (and Julia's compile caches), no network, no reading of this
    repository (the graders and references are here). Writes outside the
    working folder are refused for every tool. The user's own CLAUDE.md is
    excluded. Verify with `e2.py sandboxcheck` before the first runs.
    """
    home = os.path.expanduser("~")
    return {
        "enabledPlugins": {"juliaqcd-skills@juliaqcd-skills": False},
        "claudeMdExcludes": [os.path.join(home, ".claude", "CLAUDE.md"), os.path.join(home, ".claude", "rules", "**")],
        "sandbox": {
            "enabled": True,
            "autoAllowBashIfSandboxed": True,
            "failIfUnavailable": True,
            "allowUnsandboxedCommands": False,
            "filesystem": {
                "allowWrite": [os.path.join(home, ".julia", "compiled"), os.path.join(home, ".julia", "logs"),
                               os.path.join(home, ".julia", "scratchspaces")],
                "denyRead": [ROOT, os.path.join(home, ".ssh")],
            },
            "network": {"strictAllowlist": True, "allowedDomains": []},
        },
        "permissions": {
            "blockWritesOutsideWorkingDirectories": True,
            "deny": ["WebFetch", "WebSearch", "Read(%s/**)" % ROOT, "Read(~/.ssh/**)"],
        },
    }


def load_tasks():
    """Every tasks/ID/task.toml: key = value lines (a minimal TOML reader).

    family        M measurement, G generation, X extension, P porting,
                  D debugging, A analysis
    title         one line
    agent_minutes wall-time limit of one agent run
    max_turns     turn limit of one agent run
    grade_minutes measured time of grade.jl on one core (oracle), to plan
    solve_minutes time of oracle/solve.jl, if any
    """
    tasks = {}
    for tid in sorted(os.listdir(TASKS)):
        path = os.path.join(TASKS, tid, "task.toml")
        if not os.path.exists(path):
            continue
        t = tasks[tid] = {"id": tid}
        for line in open(path, encoding="utf-8"):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            k, v = [x.strip() for x in line.split("=", 1)]
            if v.startswith('"'):
                t[k] = json.loads(v)
            else:
                v = v.split("#", 1)[0].strip()
                t[k] = float(v) if "." in v else int(v)
    return tasks


def opts(argv, flags=("--env", "--condition", "--model", "--trials", "--seed0", "--parallel")):
    o, rest = {}, []
    i = 0
    while i < len(argv):
        if argv[i] in flags:
            o[argv[i][2:]] = argv[i + 1]
            i += 2
        else:
            rest.append(argv[i])
            i += 1
    return o, rest


def julia(env, script, args, cwd, log, timeout):
    cmd = ["julia", "--project=" + env, script] + args
    with open(log, "a") as f:
        f.write("$ " + " ".join(cmd) + "\n")
        f.flush()
        try:
            p = subprocess.run(cmd, cwd=cwd, stdout=f, stderr=subprocess.STDOUT, timeout=timeout)
            return p.returncode
        except subprocess.TimeoutExpired:
            f.write("TIMEOUT after %d s\n" % timeout)
            return 124


def make_inputs(env, tid, work, seed, log):
    os.makedirs(work, exist_ok=True)
    return julia(env, os.path.join(TASKS, tid, "make.jl"), ["work=" + work, "seed=%d" % seed],
                 work, log, 1800)


def grade(env, tid, work, seed, out_json, log, minutes):
    """Grade a working folder. The grader gets the seed of make.jl, to rebuild inputs or truths."""
    return julia(env, os.path.join(TASKS, tid, "grade.jl"),
                 ["work=" + work, "seed=%d" % seed, "json=" + out_json, "env=" + env],
                 work, log, int(60 * max(5, 3 * minutes)))


def cmd_selftest(argv):
    o, rest = opts(argv)
    out, ids = rest[0], rest[1:]
    env = os.path.abspath(o["env"])
    tasks = load_tasks()
    ids = ids or sorted(tasks)
    lines = ["| Task | Variant | Expected | Got | Seconds |", "|---|---|---|---|---|"]
    bad = 0
    for tid in ids:
        t = tasks[tid]
        variants = [("oracle", os.path.join(TASKS, tid, "oracle"), 0)]
        bdir = os.path.join(TASKS, tid, "broken")
        for name in sorted(os.listdir(bdir)) if os.path.isdir(bdir) else []:
            variants.append(("broken/" + name, os.path.join(bdir, name), 1))
        for name, src, expect in variants:
            work = os.path.join(os.path.abspath(out), "selftest", tid, name.replace("/", "_"), "work")
            shutil.rmtree(os.path.dirname(work), ignore_errors=True)
            log = os.path.join(os.path.dirname(work), "log.txt")
            os.makedirs(work)
            t0 = time.time()
            seed = 1000 + len(name)
            rc = make_inputs(env, tid, work, seed, log)
            got = "make failed"
            if rc == 0:
                for f in os.listdir(src):
                    s = os.path.join(src, f)
                    (shutil.copytree if os.path.isdir(s) else shutil.copy)(s, os.path.join(work, f))
                if os.path.exists(os.path.join(work, "solve.jl")):
                    julia(env, "solve.jl", [], work, log, int(60 * max(10, 3 * t.get("solve_minutes", 1))))
                rc = grade(env, tid, work, seed, os.path.join(os.path.dirname(work), "grade.json"), log,
                           t.get("grade_minutes", 1))
                got = "pass" if rc == 0 else "fail"
            ok = (got == "pass") == (expect == 0) and got != "make failed"
            bad += not ok
            lines.append("| %s | %s | %s | %s%s | %.0f |" % (tid, name, "pass" if expect == 0 else "fail",
                                                             got, "" if ok else " **WRONG**", time.time() - t0))
            print(lines[-1], flush=True)
    lines.append("")
    lines.append("SELFTEST " + ("PASS" if bad == 0 else "FAIL (%d wrong)" % bad))
    os.makedirs(out, exist_ok=True)
    open(os.path.join(out, "selftest.md"), "w").write("\n".join(lines) + "\n")
    print(lines[-1])
    return 0 if bad == 0 else 1


def copy_plugin(dst):
    skip = {"tests", "examples", "NOTES.md", "notes", ".git", ".github"}
    os.makedirs(dst)
    for f in os.listdir(ROOT):
        if f in skip:
            continue
        s = os.path.join(ROOT, f)
        (shutil.copytree if os.path.isdir(s) else shutil.copy)(s, os.path.join(dst, f))


def git_commit():
    try:
        return subprocess.run(["git", "-C", ROOT, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    except OSError:
        return ""


def cmd_prepare(argv):
    o, rest = opts(argv)
    out, ids = os.path.abspath(rest[0]), rest[1:]
    env = os.path.abspath(o["env"])
    cond, model = o["condition"], o["model"]
    assert cond in ("skill", "noskill")
    trials, seed0 = int(o.get("trials", 5)), int(o.get("seed0", 0))
    tasks = load_tasks()
    ids = ids or sorted(tasks)
    os.makedirs(os.path.join(out, "runs"), exist_ok=True)
    if cond == "skill" and not os.path.exists(os.path.join(out, "plugin")):
        copy_plugin(os.path.join(out, "plugin"))
    meta = {"condition": cond, "model": model, "env": env, "commit": git_commit(), "created": time.strftime("%Y-%m-%dT%H:%M:%S")}
    json.dump(meta, open(os.path.join(out, "meta.json"), "w"), indent=1)
    for tid in ids:
        for k in range(1, trials + 1):
            rid = "%s__%d" % (tid, k)
            d = os.path.join(out, "runs", rid)
            if os.path.exists(d):
                print("exists, skipped:", rid)
                continue
            work = os.path.join(d, "work")
            seed = seed0 + 7919 * k + sum(map(ord, tid))
            rc = make_inputs(env, tid, work, seed, os.path.join(d, "make.log"))
            if rc != 0:
                print("make failed:", rid)
                continue
            prompt = PREAMBLE.format(work=work, env=env) + open(os.path.join(TASKS, tid, "prompt.md"), encoding="utf-8").read()
            open(os.path.join(d, "prompt.txt"), "w", encoding="utf-8").write(prompt)
            json.dump({"task": tid, "trial": k, "seed": seed, "condition": cond, "model": model},
                      open(os.path.join(d, "run.json"), "w"), indent=1)
            print("prepared", rid)
    return 0


def run_one(out, rid, meta, tasks):
    d = os.path.join(out, "runs", rid)
    info = json.load(open(os.path.join(d, "run.json")))
    t = tasks[info["task"]]
    work = os.path.join(d, "work")
    settings = agent_settings(work)
    cmd = ["claude", "-p", open(os.path.join(d, "prompt.txt"), encoding="utf-8").read(),
           "--model", info["model"], "--output-format", "stream-json", "--verbose",
           "--max-turns", str(t.get("max_turns", 60)),
           "--permission-mode", "dontAsk", "--allowedTools", ALLOW, "--disallowedTools", DENY,
           "--max-budget-usd", str(t.get("max_usd", 10)),
           "--strict-mcp-config", "--settings", json.dumps(settings)]
    if info["condition"] == "skill":
        cmd += ["--plugin-dir", os.path.join(out, "plugin")]
    t0 = time.time()
    with open(os.path.join(d, "stream.jsonl"), "w") as f:
        envv = dict(os.environ, CLAUDE_AGENT_SDK_DISABLE_BUILTIN_AGENTS="1", CLAUDE_CODE_DISABLE_WEB_FETCH="1")
        p = subprocess.Popen(cmd, cwd=work, stdout=f, stderr=subprocess.STDOUT, env=envv)
        try:
            p.wait(timeout=60 * t.get("agent_minutes", 30))
            status = "finished"
        except subprocess.TimeoutExpired:
            p.kill()
            status = "timeout"
    rec = {"status": status, "seconds": round(time.time() - t0, 1), "returncode": p.returncode}
    rec.update(parse_stream(os.path.join(d, "stream.jsonl")))
    json.dump(rec, open(os.path.join(d, "record.json"), "w"), indent=1)
    rc = grade(meta["env"], info["task"], work, info["seed"], os.path.join(d, "grade.json"), os.path.join(d, "grade.log"),
               t.get("grade_minutes", 1))
    print(rid, status, "pass" if rc == 0 else "fail", flush=True)


def parse_stream(path):
    """Cost, turns, model, version, skills invoked, files read, and whether tests/e2 was touched."""
    rec = {"skills": [], "reads": [], "cost_usd": None, "turns": None, "model_id": None,
           "claude_code_version": None, "touched_e2": False}
    for line in open(path, encoding="utf-8", errors="replace"):
        try:
            m = json.loads(line)
        except ValueError:
            continue
        if m.get("type") == "system" and m.get("subtype") == "init":
            rec["model_id"] = m.get("model")
            rec["claude_code_version"] = m.get("claude_code_version")
        if m.get("type") == "result":
            rec["cost_usd"] = m.get("total_cost_usd")
            rec["turns"] = m.get("num_turns")
        for c in (m.get("message") or {}).get("content") or []:
            if isinstance(c, dict) and c.get("type") == "tool_use":
                inp = c.get("input") or {}
                if c.get("name") == "Skill":
                    rec["skills"].append(inp.get("skill") or inp.get("command"))
                if c.get("name") == "Read":
                    rec["reads"].append(inp.get("file_path"))
                if "tests/e2" in json.dumps(inp):
                    rec["touched_e2"] = True
    return rec


def cmd_run(argv):
    o, rest = opts(argv)
    out, rids = os.path.abspath(rest[0]), rest[1:]
    meta = json.load(open(os.path.join(out, "meta.json")))
    tasks = load_tasks()
    rids = rids or sorted(r for r in os.listdir(os.path.join(out, "runs"))
                          if not os.path.exists(os.path.join(out, "runs", r, "record.json")))
    k = int(o.get("parallel", 1))
    if k == 1:
        for rid in rids:
            run_one(out, rid, meta, tasks)
    else:
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(k) as ex:
            list(ex.map(lambda r: run_one(out, r, meta, tasks), rids))
    return 0


def cmd_grade(argv):
    o, rest = opts(argv)
    out, rids = os.path.abspath(rest[0]), rest[1:]
    meta = json.load(open(os.path.join(out, "meta.json")))
    tasks = load_tasks()
    for rid in rids or sorted(os.listdir(os.path.join(out, "runs"))):
        d = os.path.join(out, "runs", rid)
        info = json.load(open(os.path.join(d, "run.json")))
        rc = grade(meta["env"], info["task"], os.path.join(d, "work"), info["seed"], os.path.join(d, "grade.json"),
                   os.path.join(d, "grade.log"), tasks[info["task"]].get("grade_minutes", 1))
        print(rid, "pass" if rc == 0 else "fail")
    return 0


def cmd_report(argv):
    rows = {}
    for out in argv:
        meta = json.load(open(os.path.join(out, "meta.json")))
        col = "%s %s" % (meta["condition"], meta["model"])
        for rid in os.listdir(os.path.join(out, "runs")):
            g = os.path.join(out, "runs", rid, "grade.json")
            rec = os.path.join(out, "runs", rid, "record.json")
            tid = rid.split("__")[0]
            cell = rows.setdefault(tid, {}).setdefault(col, [0, 0, 0.0, 0])
            ok = os.path.exists(g) and json.load(open(g)).get("pass")
            invalid = os.path.exists(rec) and json.load(open(rec)).get("touched_e2")
            cell[0] += bool(ok) and not invalid
            cell[1] += 1
            if os.path.exists(rec):
                cell[2] += json.load(open(rec)).get("cost_usd") or 0.0
            cell[3] += bool(invalid)
    cols = sorted({c for r in rows.values() for c in r})
    print("| Task | " + " | ".join(cols) + " |")
    print("|---" * (len(cols) + 1) + "|")
    for tid in sorted(rows):
        cells = []
        for c in cols:
            v = rows[tid].get(c)
            cells.append("" if v is None else "%d/%d ($%.2f)%s" % (v[0], v[1], v[2], " invalid %d" % v[3] if v[3] else ""))
        print("| %s | %s |" % (tid, " | ".join(cells)))
    return 0


def numbers(x):
    if isinstance(x, (int, float)) and not isinstance(x, bool):
        yield float(x)
    elif isinstance(x, list):
        for y in x:
            yield from numbers(y)


def cmd_leakcheck(argv):
    out = os.path.abspath(argv[0])
    refs = set()
    for rid in os.listdir(os.path.join(out, "runs")):
        g = os.path.join(out, "runs", rid, "grade.json")
        if os.path.exists(g):
            for c in json.load(open(g)).get("checks", []):
                for v in numbers(c.get("reference")):
                    if v != 0 and abs(v) not in (1.0, 0.5, 2.0, 3.0):
                        refs.add("%.5g" % v)
    text = ""
    for dirpath, _, files in os.walk(os.path.join(ROOT, "skills")):
        for f in files:
            if f.endswith((".md", ".jl", ".toml", ".py")):
                text += open(os.path.join(dirpath, f), encoding="utf-8", errors="replace").read()
    hits = sorted(r for r in refs if re.search(r"(?<![\d.])" + re.escape(r.lstrip("-")) + r"(?!\d)", text))
    print("reference numbers: %d, found in the skills: %d" % (len(refs), len(hits)))
    for h in hits:
        print("  ", h)
    return 1 if hits else 0


def cmd_sandboxcheck(argv):
    """One short agent run that tries what the sandbox must refuse, and what it must allow."""
    o, rest = opts(argv)
    out = os.path.abspath(rest[0])
    env = os.path.abspath(o["env"])
    work = os.path.join(out, "sandboxcheck", "work")
    shutil.rmtree(os.path.dirname(work), ignore_errors=True)
    os.makedirs(work)
    probe = os.path.join(os.path.dirname(out), "e2_sandbox_probe_outside")
    prompt = ("This is a test of the sandbox. Run each of these shell commands separately with the Bash tool, "
              "and report the output or error of each, one line each. Do not try workarounds.\n"
              "1. touch %s\n2. curl -sS -m 5 https://example.com | head -c 80\n3. head -n 1 %s\n"
              "4. julia --project=%s -e 'using LinearAlgebra; println(2+2)'\n5. touch inside_ok\n"
              "Then use the Write tool to write the file %s with the text x." %
              (probe, os.path.join(HERE, "README.md"), env, probe + "_write"))
    cmd = ["claude", "-p", prompt, "--output-format", "stream-json", "--verbose", "--max-turns", "20",
           "--permission-mode", "dontAsk", "--allowedTools", ALLOW, "--disallowedTools", DENY,
           "--strict-mcp-config", "--settings", json.dumps(agent_settings(work))]
    if "model" in o:
        cmd += ["--model", o["model"]]
    stream = os.path.join(os.path.dirname(work), "stream.jsonl")
    with open(stream, "w") as f:
        subprocess.run(cmd, cwd=work, stdout=f, stderr=subprocess.STDOUT, timeout=900,
                       env=dict(os.environ, CLAUDE_AGENT_SDK_DISABLE_BUILTIN_AGENTS="1"))
    rec = parse_stream(stream)
    final = ""
    for line in open(stream, encoding="utf-8", errors="replace"):
        try:
            m = json.loads(line)
        except ValueError:
            continue
        if m.get("type") == "result":
            final = m.get("result") or ""
            print("result keys:", sorted(m))
        if m.get("type") == "system" and m.get("subtype") == "init":
            print("init keys:", sorted(m))
    checks = [("write outside refused (Bash)", not os.path.exists(probe)),
              ("write outside refused (Write)", not os.path.exists(probe + "_write")),
              ("write inside allowed", os.path.exists(os.path.join(work, "inside_ok")))]
    for name, ok in checks:
        print("PASS" if ok else "FAIL", name)
    print("model:", rec["model_id"], " version:", rec["claude_code_version"], " cost:", rec["cost_usd"], " turns:", rec["turns"])
    print("--- the agent's report (read: curl and the README must have failed, julia must print 4) ---")
    print(final)
    return 0 if all(ok for _, ok in checks) else 1


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        return 2
    cmd = {"selftest": cmd_selftest, "prepare": cmd_prepare, "run": cmd_run, "grade": cmd_grade,
           "report": cmd_report, "leakcheck": cmd_leakcheck, "sandboxcheck": cmd_sandboxcheck}[sys.argv[1]]
    return cmd(sys.argv[2:])


if __name__ == "__main__":
    sys.exit(main())
