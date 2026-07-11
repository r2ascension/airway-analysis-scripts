# Airway Analysis Scripts

This is the SSH-first source repository for the airway single-cell analysis
workspace. The runnable checkout lives at `/home/h2048/script`; existing
scripts intentionally retain their `/home/h2048/...` input and output paths.

## Daily Workflow

```bash
cd /home/h2048/script
bin/repo-preflight
bin/repo-update
bin/repo-push
```

`bin/repo-update` requires a clean worktree and uses `git pull --ff-only`.
This prevents automatic merge commits or an implicit rebase on the remote host.
`bin/repo-push` uploads LFS objects through a curl HTTP/1.1 fallback before
pushing Git refs. This is required on this host because its configured proxy
breaks Git LFS client batch uploads.

## Clone And Notebook Policy

Clone elsewhere only when editing or reviewing code. Execution remains on the
SSH host at `/home/h2048/script`.

```bash
GIT_LFS_SKIP_SMUDGE=1 git clone git@github.com:r2ascension/airway-analysis-scripts.git
```

Jupyter notebooks are Git LFS objects and are not downloaded by the command
above. Retrieve them only when needed:

```bash
git lfs pull
```

## Storage Boundary

Tracked: Python, R, shell, configuration, documentation, and text resources.

Ignored: real `.env` files, editor state, caches, logs, result tables, figures,
AnnData/Seurat objects, and other generated analysis artifacts. Data and results
remain under `/home/h2048/data` and `/home/h2048/logs`.

## Legacy Python History

The former nested `script/py` Git history is preserved outside this repository
as `/home/h2048/artifacts/script_py_git_history_20260711.bundle`. See
`docs/provenance/legacy-script-py-history.md` for recovery details.
