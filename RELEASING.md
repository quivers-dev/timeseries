# Releasing a version

A workspace release records its Git commit and the selected version of each
member. Set member versions in their `qvr.toml` files and the workspace
version in `.github/qvr-ci.toml`.

## What needs to be available first?

Host the workspace in the public `quivers-dev/timecourse-models` repository
configured in `.github/qvr-ci.toml`. Consumers fetch member sources at the
published Git commit. Wait until Quivers 0.90.0 is available on PyPI so CI can
install the version pinned in the setup action with its Layers extra.

## What runs before a release?

On pull requests and pushes to `main`, the layout job checks the member
manifests. The source job builds each member against its path-linked
siblings and runs its literate checks on Linux and macOS. The setup action
names the released Quivers version.

## What happens when I publish a GitHub release?

1. Set each changed member's version and changelog, raise dependency
   minimums where required, and set the workspace version in
   `.github/qvr-ci.toml`.
2. Merge to `main` and wait for the layout job and every member's source job
   to pass on the merge commit.
3. Tag that commit `vMAJOR.MINOR.PATCH` and publish a stable GitHub
   release. For the initial release, save the notes as `release-notes.md`
   and use these commands.

   ```sh
   git tag -a v0.1.0 -m "timecourse-models 0.1.0"
   git push origin v0.1.0
   gh release create v0.1.0 --verify-tag --title "timecourse-models 0.1.0" --notes-file release-notes.md
   ```

4. Inspect the publication plan from the verified-tag job, then approve
   the `package-index` deployment. The publisher writes the member
   records before the workspace record.
5. The public verification job installs the published workspace and its
   members in a fresh consumer.

A publication resumed after an interruption reuses records that already
match the plan's source and versions.

## Which credential does GitHub need?

Set `QVR_ATPROTO_APP_PASSWORD` as a secret in the `package-index`
environment using a dedicated app password for `quivers.dev`. Configure the
environment to require a maintainer's review and permit only version tags.
Only the publishing step receives the password. [Package publication and grants](https://quivers.dev/reference/qvr/packages/#publish-and-grant-a-name)
