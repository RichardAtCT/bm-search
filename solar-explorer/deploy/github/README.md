# Everything Orrery on GitHub

The site runs entirely on GitHub: Pages hosts it, Actions build the orbit data, and
candidates arrive as issues.

## Layout of the standalone repo

```
site/        the page (index.html, app.js, core.js, orbit.js, worker.js); site/data is built, never committed
build/       build_data.py (MPC files -> site/data)
tools/       fetch_mpc.sh, check_issue.js, export_candidates.js, lib.js
test/        accuracy checks against JPL Horizons and SkyBoT
.github/     the two workflows and the issue form in this folder
```

`bash solar-explorer/deploy/make_repo.sh /path/to/new/repo` copies everything into that layout.

## One-time setup

1. Settings → Pages → Source: **GitHub Actions**.
2. Create the labels: `candidate`, `lead`, `known`, `needs-check`, `needs-info`, `accepted`
   (`tools/labels.sh` does it with `gh`).
3. Run **Build and deploy site** once by hand (Actions tab). It downloads the MPC files
   (~95 MB), builds ~35 MB of data and deploys. Afterwards it runs on the 1st of each month,
   on every push to `main`, and whenever a candidate gets or loses `accepted`.

## How a submission flows

1. Someone presses **Check**, then **Submit on GitHub** on the site. This opens a pre-filled
   issue form, so they need a GitHub account.
2. **Check candidate** runs the same known-object check as the page (every MPC orbit, plus
   comets). It comments the result and labels the issue `known`, `needs-check`, `lead` or `needs-info`.
3. A maintainer adds `accepted` to list it on the site. The next deploy writes `site/data/candidates.json`.

Issue text is treated as data: the bot quotes user fields as inline code, and the page shows
them with `textContent` or escaped. Links are kept only if they start with `https://`.
