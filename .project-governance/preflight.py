"""Read-only mandatory preflight for authorized managed projects (stdlib + gh CLI)."""
import argparse
import hashlib
import json
import os
import subprocess
import sys

def api(path):
    p = subprocess.run(["gh", "api", path], check=True, capture_output=True, encoding="utf-8")
    return json.loads(p.stdout)

def sha256(data):
    return hashlib.sha256(data).hexdigest()

def read_file(repo, path, ref):
    import base64
    from urllib.parse import quote
    data = api(f"repos/{repo}/contents/{quote(path, safe='/')}?ref={quote(ref, safe='')}")
    if data.get("encoding") != "base64":
        raise ValueError(f"Unsupported file encoding: {path}")
    return base64.b64decode(data["content"]), data["sha"]

def head(repo):
    return api(f"repos/{repo}/git/ref/heads/main")["object"]["sha"]

def verify_version(manifest, files):
    for name, digest in manifest["sha256"].items():
        if name not in files or sha256(files[name]) != digest:
            raise ValueError("Rule digest mismatch: " + name)

def inspect(repo, central, project):
    central_sha = head(central)
    source_manifest, _ = read_file(central, "RULES_VERSION.json", central_sha)
    source = json.loads(source_manifest)
    registry, _ = read_file(central, "PROJECT_REGISTRY.json", central_sha)
    projects = json.loads(registry)["projects"]
    scope = next((x for x in projects if x["id"] == project and x.get("repo") == repo), None)
    if not scope:
        raise ValueError("Project/repository scope is not registered")
    main_sha = head(repo)
    local_manifest, _ = read_file(repo, ".project-governance/RULES_VERSION.json", main_sha)
    local = json.loads(local_manifest)
    if local != source:
        raise ValueError("Local rules are stale; sync required")
    files = {name: read_file(repo, ".project-governance/" + name, main_sha)[0] for name in source["sha256"]}
    verify_version(source, files)
    scope_config, _ = read_file(repo, ".project-governance/PROJECT_SCOPE.json", main_sha)
    if json.loads(scope_config)["projects"] != [x for x in projects if x.get("repo") == repo]:
        raise ValueError("Project scope mapping is stale; sync required")
    paths = ["AGENTS.md", ".project-governance/PROJECT_RULES.md", ".project-governance/PROJECT_SCOPE.json"] + scope.get("required_paths", [])
    retrieved = {}
    for path in dict.fromkeys(paths):
        body, blob = read_file(repo, path, main_sha)
        retrieved[path] = {"blob_sha": blob, "bytes": len(body)}
    prs = api(f"repos/{repo}/pulls?state=open&per_page=10&sort=updated&direction=desc")
    runs = api(f"repos/{repo}/actions/runs?per_page=5")
    if head(central) != central_sha or head(repo) != main_sha:
        raise ValueError("Main moved during preflight; retry against new SHA")
    receipt = {"status": "PASS" if scope.get("canonical_state") == "registered" else "HOLD",
               "project": project, "repo": repo, "main_sha": main_sha,
               "central_sha": central_sha, "version": source["version"],
               "retrieved": retrieved, "recent_open_prs": [{"number": p["number"], "head_sha": p["head"]["sha"]} for p in prs],
               "recent_workflows": [{"id": r["id"], "status": r["status"], "conclusion": r["conclusion"]} for r in runs.get("workflow_runs", [])],
               "canonical_state": scope.get("canonical_state"),
               "next": "Read and interpret registered files; verify applicable checks and writer ownership before mutations."}
    if receipt["status"] == "HOLD":
        receipt["reason"] = "Canonical task/handoff source not yet confirmed; read-only setup and diagnosis only."
    return receipt

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--repo", required=True)
    p.add_argument("--central", default=os.environ.get("PROJECT_RULES_SOURCE"))
    p.add_argument("--project", required=True)
    a = p.parse_args()
    try:
        if not a.central:
            raise ValueError("Authorized central repository required (--central)")
        result = inspect(a.repo, a.central, a.project)
    except Exception as e:
        result = {"status": "HOLD", "reason": str(e)}
    print(json.dumps(result, ensure_ascii=True, indent=2))
    return 0 if result["status"] == "PASS" else 2

if __name__ == "__main__":
    sys.exit(main())
