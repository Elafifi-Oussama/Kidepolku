# Move Kidepolku 0.2.0 to another computer

The project owner controls publication. The commands in the GitHub section are future instructions. No remote, push, tag or licence is required to run the pilot locally. Use Git, Bash and Python 3.11+ on Linux or macOS. Run commands in the same terminal unless stated otherwise.

## 1. Download the two exports

Save the following three files from the cloud checkout to an empty local directory using your authenticated workspace access. Keep the Git bundle private.

- `Kidepolku-0.2.0-validation-source.tar.gz` is the committed source snapshot. It contains examples, tests, small reference fixtures and the validation kit.
- `Kidepolku-0.2.0-validation.bundle` is the self-contained Git history through the validation commit on main. Use this file for a clone that retains commit IDs.
- `SHA256SUMS` contains both file checksums. Compare the values to the separate handoff report before trusting the file.

The same files live in `dist/` under the cloud checkout. They are intentionally untracked. In a Codex client with file download support, open the repository files, locate each export in `dist/` and use **Save as**. Download promptly while the environment is available. Do not copy the whole workspace or share a working directory containing pilot data.

### Alternative from a local terminal

Use a local machine with OpenSSH, a signed-in Codex CLI supporting `codex tcp-tunnel`, and SSH access to the selected cloud environment. In an empty local folder, run the commands below. The handoff supplies the cloud environment ID, SSH user, absolute export directory and verified host fingerprint. Enter the exact mixed-case ID. Confirm the host fingerprint on first use and stop on a mismatch. Use a fixed remote directory without spaces or shell metacharacters.

```bash
read -r -p "Cloud environment ID: " env_id
read -r -p "SSH user: " cloud_user
read -r -p "Absolute export directory: " export_dir
ssh -o 'ProxyCommand=codex tcp-tunnel --environment-id %n' "$cloud_user@$env_id" "cd '$export_dir' && tar -cf - Kidepolku-0.2.0-validation-source.tar.gz Kidepolku-0.2.0-validation.bundle SHA256SUMS" > transfer.tar
tar -tf transfer.tar
```

Check that exactly the three expected filenames appear, then run `tar -xf transfer.tar`. This transfer uses your own authenticated tunnel. No web server or GitHub upload is needed.

## 2. Verify before extracting or cloning

Open a terminal in the download directory. Copy the full 40-character commit ID from the handoff when prompted. The ID and archive hash must live outside the committed tree because including either inside the same commit would change the bytes being verified.

```bash
read -r -p "Expected full validation commit: " expected
# Linux
sha256sum -c SHA256SUMS
# On macOS use shasum -a 256 -c SHA256SUMS instead.
# Read the Git header and drain the rest so gzip can finish the integrity check.
gzip -dc Kidepolku-0.2.0-validation-source.tar.gz | (git get-tar-commit-id && cat >/dev/null)
git bundle list-heads Kidepolku-0.2.0-validation.bundle refs/heads/main
```

Stop if either checksum fails or either commit differs from the handoff. A checksum detects accidental changes. Its trust depends on obtaining the expected value independently.

**Source-only option** for an offline review or a researcher who does not need history. Use an empty directory to avoid overwriting files.

```bash
tar -tzf Kidepolku-0.2.0-validation-source.tar.gz
tar -xzf Kidepolku-0.2.0-validation-source.tar.gz
```

Open `Kidepolku-0.2.0/docs/RESEARCHER_QUICKSTART.md`. This snapshot contains no .git directory. Initializing a new Git repository in that folder would create a different history.

**History-preserving option** for future development or GitHub. From the directory containing the bundle, run

```bash
git clone --branch main ./Kidepolku-0.2.0-validation.bundle Kidepolku
cd Kidepolku
git bundle verify ../Kidepolku-0.2.0-validation.bundle
git fsck --full
git rev-parse HEAD
test "$(git rev-parse HEAD)" = "$expected" && echo "Commit verified"
git status --short --branch
git remote -v
```

Expect the verified message, main and no changed files. At this point origin refers to the local bundle. Keep that file as an offline backup. Confirm that the template still contains only blank slots, the owner has reviewed the entire history and private notes are stored elsewhere.

## 3. Check the clone locally

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[dev]'
python -m pytest -q
ruff check .
ruff format --check .
mypy
python -m mypy docs/validation/summarize.py
python -m build
python examples/water_check.py
python examples/lennard_jones_lammps.py --dry-run
git status --short
```

The optional integration tests skip when `lmp` is absent. See the [researcher guide](RESEARCHER_QUICKSTART.md) to test a real local run. Do not stage run folders, archives, participant information, Git credentials or the optional engine.

## 4. Create a private GitHub repository when ready

1. Confirm ownership and [licence options](LICENCE_OPTIONS.md). Keep the first remote private. Check the author identities already present in Git history. Configure your preferred GitHub no-reply address locally for future commits and annotated tags if appropriate.
2. In your own browser sign in to GitHub and open [New repository](https://github.com/new). Select the intended owner, name the repository `Kidepolku`, choose **Private** and leave README, .gitignore and licence initialization off. Create an empty repository.
3. Authenticate using your own local Git credential manager or the browser flow from `gh auth login --web --git-protocol https` followed by `gh auth setup-git`. Never paste a password or access token into a repository, terminal command, issue or chat.
4. In the verified clone, enter only the GitHub owner or organization name when prompted. These steps assume origin still points to the local bundle.

```bash
git remote rename origin transfer
read -r -p "GitHub owner: " owner
git remote add origin "https://github.com/${owner}/Kidepolku.git"
git remote -v
git ls-remote origin
git status --short --branch
git rev-parse main
```

Inspect the URLs. Stop if the target is wrong, has existing refs, the checkout is dirty or main differs from the reviewed commit. Do not force-push. When ready to transfer the reviewed history, run

```bash
git push -u origin main
git ls-remote origin refs/heads/main
```

## 5. Tag the exact reviewed commit when approved

First check for an existing tag on either side. If one already exists, inspect it and stop. Never move a published tag to another commit.

```bash
git tag --list v0.2.0
git ls-remote --tags origin refs/tags/v0.2.0
git show --no-patch --oneline "$expected"
```

After confirming the commit and the identity Git will record for the tag, run

```bash
git tag -a v0.2.0 "$expected" -m "Kidepolku 0.2.0 with researcher validation kit"
git rev-parse 'v0.2.0^{commit}'
git push origin refs/tags/v0.2.0
git ls-remote origin 'refs/tags/v0.2.0^{}'
```

The peeled remote tag should match the reviewed commit. Creating a tag does not publish to PyPI.

## Regenerate exports for a later reviewed commit

From the root of a clean checkout on main, verify that HEAD is the intended commit. Choose new filenames for a different version. The source command reads only the Git tree. The bundle contains main's complete reachable history, which must be reviewed separately.

```bash
git status --short --branch
git rev-parse HEAD
mkdir -p dist
git archive --format=tar.gz --prefix=Kidepolku-0.2.0/ --output=dist/Kidepolku-0.2.0-validation-source.tar.gz HEAD
git bundle create dist/Kidepolku-0.2.0-validation.bundle refs/heads/main
(cd dist && sha256sum Kidepolku-0.2.0-validation-source.tar.gz Kidepolku-0.2.0-validation.bundle > SHA256SUMS)
```
