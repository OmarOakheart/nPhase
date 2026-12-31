"""Release helper used by .github/workflows/bump-develop.yml and publish.yml."""

import glob
import os
import re
import subprocess
import sys

RELEASE_TAG_RE = re.compile(r"^v?(\d+)\.(\d+)\.(\d+)$")
DEV_TAG_RE = re.compile(r"^v?(\d+)\.(\d+)\.(\d+)\.dev\d+$")
BREAKING_RE = re.compile(r"^[a-zA-Z]+(\([^)]+\))?!:")
FEAT_RE = re.compile(r"^feat(\([^)]+\))?:")


def write_output(key, value):
    with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as fh:
        fh.write(f"{key}={value}\n")


def git(*args, check=True):
    return subprocess.run(
        ["git", *args],
        capture_output=True,
        text=True,
        check=check,
    )


def parse_tags(all_tags):
    release_tuples = []
    dev_tuples = []
    for tag in all_tags:
        rel_match = RELEASE_TAG_RE.match(tag)
        if rel_match:
            release_tuples.append(tuple(int(x) for x in rel_match.groups()))
            continue
        dev_match = DEV_TAG_RE.match(tag)
        if dev_match:
            dev_tuples.append(tuple(int(x) for x in dev_match.groups()))
    highest_release = max(release_tuples) if release_tuples else (0, 0, 0)
    highest_dev = max(dev_tuples) if dev_tuples else (0, 0, 0)
    return highest_release, highest_dev


def latest_reachable_tag():
    res = git("describe", "--tags", "--abbrev=0", check=False)
    if res.returncode != 0:
        return None
    tag = res.stdout.strip()
    return tag or None


def detect_bump_from_commits(since_tag):
    rev_range = f"{since_tag}..HEAD" if since_tag else "HEAD"
    lines = git("log", rev_range, "--pretty=%B").stdout.splitlines()
    if any("BREAKING CHANGE" in line or BREAKING_RE.match(line.strip()) for line in lines):
        return "major"
    if any(FEAT_RE.match(line.strip()) for line in lines):
        return "minor"
    return "patch"


def apply_bump(base_tuple, bump_type):
    major, minor, patch = base_tuple
    if bump_type == "major":
        return (major + 1, 0, 0)
    if bump_type == "minor":
        return (major, minor + 1, 0)
    if bump_type == "patch":
        return (major, minor, patch + 1)
    sys.exit(f"Unsupported bump type: {bump_type}")


def bump_develop():
    event_name = os.environ["EVENT_NAME"].strip()
    manual_bump = os.environ.get("MANUAL_BUMP", "").strip()

    if event_name == "push":
        head_msg = git("log", "-1", "--pretty=%B").stdout.lower()
        if "[skip bump]" in head_msg or "[skip release]" in head_msg:
            print("Skipping dev bump: skip marker found in HEAD commit message.")
            write_output("should_tag", "false")
            return

        head_tags = [t.strip() for t in git("tag", "--points-at", "HEAD").stdout.splitlines() if t.strip()]
        if any(RELEASE_TAG_RE.match(t) or DEV_TAG_RE.match(t) for t in head_tags):
            print(f"Skipping dev bump: HEAD already has version tag(s): {head_tags}")
            write_output("should_tag", "false")
            return

    all_tags = [t.strip() for t in git("tag", "--list").stdout.splitlines() if t.strip()]
    highest_release, highest_dev = parse_tags(all_tags)
    base_tuple = max(highest_release, highest_dev)

    if event_name == "workflow_dispatch":
        bump_type = manual_bump
    else:
        bump_type = detect_bump_from_commits(latest_reachable_tag())

    new_tuple = apply_bump(base_tuple, bump_type)
    new_version = f"{'.'.join(map(str, new_tuple))}.dev0"
    new_tag = f"v{new_version}"

    if new_tag in all_tags:
        sys.exit(f"Git tag '{new_tag}' already exists.")

    write_output("should_tag", "true")
    write_output("version", new_version)
    write_output("tag", new_tag)
    print(f"Base: {'.'.join(map(str, base_tuple))} | Bump: {bump_type} -> {new_tag}")


def decide():
    event_name = os.environ["EVENT_NAME"].strip()
    manual_bump = os.environ.get("MANUAL_BUMP", "").strip()

    if event_name == "push":
        head_msg = git("log", "-1", "--pretty=%B").stdout.lower()
        if "[skip release]" in head_msg:
            print("Skipping release: '[skip release]' found in HEAD commit message.")
            write_output("should_publish", "false")
            return

        head_tags = [t.strip() for t in git("tag", "--points-at", "HEAD").stdout.splitlines() if t.strip()]
        if any(RELEASE_TAG_RE.match(t) for t in head_tags):
            print(f"Skipping release: HEAD already has release tag(s): {head_tags}")
            write_output("should_publish", "false")
            return

    all_tags = [t.strip() for t in git("tag", "--list").stdout.splitlines() if t.strip()]
    highest_release, highest_dev = parse_tags(all_tags)
    latest_release = highest_release

    if event_name == "workflow_dispatch" and manual_bump in {"patch", "minor", "major"}:
        base_tuple = max(latest_release, highest_dev)
        target_tuple = apply_bump(base_tuple, manual_bump)
        reason = f"manual {manual_bump} from {'.'.join(map(str, base_tuple))}"
    elif highest_dev > latest_release:
        target_tuple = highest_dev
        reason = f"promote develop version over {'.'.join(map(str, latest_release))}"
    else:
        bump_type = detect_bump_from_commits(latest_reachable_tag())
        target_tuple = apply_bump(latest_release, bump_type)
        reason = f"{bump_type} bump from {'.'.join(map(str, latest_release))}"

    new_version = ".".join(map(str, target_tuple))
    new_tag = f"v{new_version}"

    if new_tag in all_tags:
        sys.exit(f"Git tag '{new_tag}' already exists.")

    write_output("should_publish", "true")
    write_output("version", new_version)
    write_output("tag", new_tag)
    print(f"Release decision ({reason}) -> {new_tag}")


def check_wheel():
    wheels = glob.glob("dist/*.whl")
    if len(wheels) != 1:
        sys.exit(f"Expected exactly 1 wheel in dist/, found {len(wheels)}: {wheels}")

    wheel_name = os.path.basename(wheels[0])
    wheel_version = wheel_name.split("-")[1]

    expected_tag = os.environ.get("EXPECTED_TAG", "").strip()
    if expected_tag:
        tag_version = expected_tag[1:] if expected_tag.startswith("v") else expected_tag
        if wheel_version != tag_version:
            sys.exit(
                f"Release tag version '{tag_version}' (from tag '{expected_tag}') "
                f"does not match built wheel version '{wheel_version}' ({wheel_name})."
            )
        print(f"Verified release tag '{expected_tag}' matches wheel version '{wheel_version}'.")
    else:
        print(f"Built wheel version: {wheel_version}")

    write_output("version", wheel_version)


def main():
    commands = {
        "bump-develop": bump_develop,
        "decide": decide,
        "check-wheel": check_wheel,
    }
    if len(sys.argv) != 2 or sys.argv[1] not in commands:
        sys.exit(f"Usage: {sys.argv[0]} [{'|'.join(commands)}]")
    commands[sys.argv[1]]()


if __name__ == "__main__":
    main()
