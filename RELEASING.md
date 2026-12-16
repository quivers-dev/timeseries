# Releasing

The workspace is released from GitHub Actions by `qvr ci`. Members keep
independent versions, and a workspace release pins the member versions
current at its tag.

1. Prepare the release on a branch:
   - bump the version in the `qvr.toml` of each changed member;
   - add an entry for the new version to that member's `CHANGELOG.md`;
   - raise sibling dependency minimums that the change requires;
   - set `[release].version` in `.github/qvr-ci.toml` to the new workspace version.
2. Merge to `main`, then wait until the `Check and release the workspace`
   workflow passes on the push. That includes the layout job and every
   `Check <member> (<os>)` job.
3. Tag the merge commit `v<workspace version>` and publish a GitHub release
   for the tag:

   ```sh
   git tag -a v0.1.0 -m "timecourse-models 0.1.0"
   git push origin v0.1.0
   gh release create v0.1.0 --title "timecourse-models 0.1.0" --notes-file <notes>
   ```

4. The `Plan publication at the verified tag` job checks that the main run
   passed and writes the publication plan. Approve the `package-index`
   environment to let `Publish the member and workspace records` run, which
   needs the `QVR_ATPROTO_APP_PASSWORD` secret of `quivers.dev`.
5. `Verify the public workspace and member records` installs the published
   members in a fresh consumer.

A failed publish can be rerun; records already written at the release
source are reused.
