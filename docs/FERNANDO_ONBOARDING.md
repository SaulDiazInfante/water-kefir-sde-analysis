# Set up your own copy of the water kefir analysis

Fernando, fill in your GitHub username below (it appears twice) and paste this prompt into your coding assistant. Ask Saul if he wants you to start from a specific branch, tag, or commit. If the source is private, ask him to grant your GitHub account access first.

---

I’m Fernando. Help me clone Saul’s `water-kefir-sde-analysis` project and set up a standalone GitHub repository under my own account. My copy should retain the source commit history and let me bring in Saul’s updates when I choose.

- Saul’s source repository URL: `https://github.com/SaulDiazInfante/water-kefir-sde-analysis.git`
- My GitHub username: `PASTE_FERNANDO_USERNAME_HERE`
- My repository name: `water-kefir-sde-analysis`
- Visibility: private
- Starting revision: use Saul’s default branch unless he gave me a specific branch, tag, or commit.

Ask me for any missing values before using them. Check that Git is installed, that I can read the source repo, and that my GitHub credentials belong to my account. Use a fresh local directory. If a local directory or a GitHub repo with the intended name already contains work, inspect it with me before proceeding.

## Clone and connect my GitHub repository

Create an empty private repository under my personal GitHub account. In GitHub’s **New repository** form, leave the README, `.gitignore`, and license initialization options off so the first push can use the source history. If I need to create it in the browser, show me where, then continue after it exists. [GitHub’s setup guide](https://docs.github.com/en/migrations/importing-source-code/using-the-command-line-to-import-source-code/adding-locally-hosted-code-to-github)

Use the commands below in a POSIX-compatible shell such as Bash or Git Bash. Substitute my real URLs and check the repository contents, current branch, and remotes as you go.

```bash
source_url='https://github.com/SaulDiazInfante/water-kefir-sde-analysis.git'
destination_url='https://github.com/PASTE_FERNANDO_USERNAME_HERE/water-kefir-sde-analysis.git'

git clone "$source_url" water-kefir-sde-analysis
cd water-kefir-sde-analysis
git remote rename origin upstream
git remote add origin "$destination_url"
git config remote.pushDefault origin
git remote -v
git remote show upstream
git status --short --branch
git log -1 --oneline
```

Record the upstream branch and starting commit. If Saul supplied a branch, tag, or commit, check it out on a named local branch before pushing so the first push starts at the requested revision. For a tag or commit, use a branch name appropriate for that baseline and confirm which upstream branch future updates should come from.

Check that `origin` points to my account and `upstream` points to Saul. Push my current branch to my GitHub repo and set its tracking branch there.

```bash
git push -u origin HEAD
git branch -vv
git ls-remote --symref origin HEAD
git status --short --branch
```

Confirm on GitHub that the repository is private, belongs to my account, and shows the expected branch and commit. Use my repository for all pushes.

## Verify the checkout

From the project root, read `README.md` and `AGENTS.md`. With GNU Fortran, Make, Python 3, and `rsvg-convert` available, run `make test` and `make plot`. Report missing dependencies, test failures, and compiler warnings. Tell me which `outputs/run_.../` directory contains the figures and check `git status --short` afterward. Keep the bundled raw CSV intact. The project ignores generated output and build products.

## Bring in Saul’s updates

Keep a branch for upstream updates and do my analysis changes on a separate branch such as `fernando/analysis`. If both default branches are `main`, use this from a clean working tree to update my GitHub copy. Substitute the branch names you verified if they differ.

```bash
git switch main
git pull --ff-only origin main
git fetch upstream
git merge --ff-only upstream/main
git push origin main
```

If a fast-forward fails, show me the branch history so we can decide how to integrate the changes. Once the update is in my `main`, help me merge it into my analysis branch when I’m ready. Finish by giving me my GitHub URL, the local folder, the starting commit, and the exact sync commands for my branch names.
