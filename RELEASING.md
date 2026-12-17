# Releasing a version

A workspace release records its Git commit and the selected version of each
member. Set member versions in their `qvr.toml` files and the workspace
version in `.github/qvr-ci.toml`.

## What needs to be available first?

The workspace must be in the public `quivers-dev/timeseries` repository that
`.github/qvr-ci.toml` names, since consumers fetch member sources at the
published Git commit. The Quivers version that the setup action pins must be
available on PyPI.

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
   git tag -a v0.1.0 -m "timeseries 0.1.0"
   git push origin v0.1.0
   gh release create v0.1.0 --verify-tag --title "timeseries 0.1.0" --notes-file release-notes.md
   ```

4. The verified-tag job writes a publication plan, and the publisher then
   writes the member records before the workspace record. Publication starts
   without an approval step, so publish the GitHub release only when the
   members are ready.
5. The public verification job installs the published workspace and its
   members in a fresh consumer.

A publication resumed after an interruption reuses records that already
match the plan's source and versions.

## Which credential does GitHub need?

Set `QVR_ATPROTO_APP_PASSWORD` as a secret in the `package-index`
environment using a dedicated app password for `quivers.dev`. Configure the
environment to permit only version tags.
Only the publishing step receives the password. The Quivers reference explains
[package publication and grants](https://quivers.dev/reference/qvr/packages/#publish-and-grant-a-name).

## How do I record where the packages come from?

[Provenance claims](https://quivers.dev/reference/qvr/packages/#splits-and-merges) record which published packages the members come from. They name published releases, so write them after the release is verified. `derive` drafts a claim and lists the symbols that it cannot pair, and those must be paired or dropped by hand before the claim is published.

```sh
qvr provenance derive --from @aaronstevenwhite.io/response_models@0.1.0 \
  --to @quivers.dev/convolution@0.1.0 --to @quivers.dev/observation@0.1.0 \
  --to @quivers.dev/chronometry@0.1.0 --to @quivers.dev/reading@0.1.0 \
  --to @quivers.dev/electrophysiology@0.1.0 --to @quivers.dev/eeg@0.1.0 \
  --to @quivers.dev/meg@0.1.0 --to @quivers.dev/fmri@0.1.0 --draft response-models.json
qvr provenance derive --from @aaronstevenwhite.io/timecourse@0.1.0 \
  --to @quivers.dev/clocks@0.1.0 --draft clocks.json
```

Publish each completed draft with `qvr provenance publish FILE`. The account that published the sources then runs the `qvr provenance endorse` command that `publish` prints.

The workspace claim rests on these two claims and on the succession of `timecourse`. Pass the URI of each with `--witness`, and name each member that has no source with `--new`. Check the result with `--dry-run` before writing it.

```sh
qvr provenance workspace --kind factored --from @aaronstevenwhite.io/parser_linking@0.1.0 \
  --to @quivers.dev/timeseries@0.1.0 --witness URI --new REL --dry-run
```
