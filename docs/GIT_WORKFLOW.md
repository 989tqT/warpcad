# Git & Release Workflow

Manual commands for Windows PowerShell 5.1. Global git config on this workstation uses `init.defaultbranch=main`, `commit.gpgsign=true`, and `gpg.format=ssh`, so commit and tag commands trigger SSH signing.

## 1. Initial Commit & Push

Review staged files before committing:

```powershell
Set-Location C:\lab\prj\warpcad
git status
git add .
git diff --cached --stat
git commit -S -m "docs: bootstrap warpcad spec v0.1 and github setup"
git push -u origin main
```

If you want to push without signing temporarily (not recommended if SSH signing is configured), drop `-S` only when overriding config deliberately.

## 2. Optional GitHub Repo Metadata

Update repository description and topics via GitHub CLI (`gh`):

```powershell
gh repo edit 989tqT/warpcad --description "Spacecraft design CAD & 6-DOF orbital dynamics simulator (spec v0.1)"
gh repo edit 989tqT/warpcad --add-topic aerospace,cad,astrodynamics,spacecraft,simulation,physics,orbital-mechanics
```

Optional branch protection check: enable PR reviews and require `docs-check` on `main` in GitHub Settings -> Branches (or Rulesets).

## 3. Daily Feature Branch Flow

```powershell
git checkout -b spec/phase0-stack-decision
# make edits, run local checks
git add <files>
git commit -S -m "spec: lock phase 0 stack and license"
git push -u origin spec/phase0-stack-decision
gh pr create --fill
```

## 4. Tagging & GitHub Releases (SemVer 2.0.0)

Use annotated, signed tags (`vMAJOR.MINOR.PATCH` or prerelease `v0.1.0-alpha.1`):

```powershell
# create signed annotated tag on verified main commit
git checkout main
git pull --ff-only
git tag -s v0.1.0-spec -m "warpCAD Specification v0.1.0"
git push origin v0.1.0-spec

# draft prerelease on GitHub from tag
gh release create v0.1.0-spec --title "warpCAD v0.1.0-spec" --notes "Initial Product & Technical Specification v0.1 and repository setup." --prerelease
```

For future stable releases:

```powershell
git tag -s v0.2.0 -m "warpCAD v0.2.0"
git push origin v0.2.0
gh release create v0.2.0 --title "warpCAD v0.2.0" --generate-notes
```

Never move or force-push an already published tag. Cut a new patch tag instead.

## 5. Local Docs Check (Matches CI)

```powershell
python -c "import re,sys,yaml; from pathlib import Path; r=Path('.'); ys=list((r/'.github').rglob('*.yml'))+list((r/'.github').rglob('*.yaml')); [yaml.safe_load(f.read_text('utf-8')) for f in ys]; rx=re.compile(r'\[[^\]]+\]\(([^)]+)\)'); br=[f'{m}->{t}' for m in r.rglob('*.md') if '.git' not in m.parts for t in (x.strip().split('#',1)[0].split(' ',1)[0] for x in rx.findall(re.sub(r'\x60\x60\x60.*?\x60\x60\x60','',m.read_text('utf-8'),flags=re.S))) if t and not re.match(r'^(https?|mailto|file):',t) and not (m.parent/t).resolve().exists()]; print(f'yaml={len(ys)} broken={len(br)}'); sys.exit(bool(br))"
```
