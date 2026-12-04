# Publish the MATLAB-verified candidate

The documented execution used version 0.2.1-rc1. All .m source files in this
package are byte-identical to that tested candidate; documentation was updated.

1. Review the final source and numerical evidence with both authors.
2. Upload the CONTENTS of the PorousLTNE directory to the root of the existing
   repository, preserving src/+plt, tests, examples and docs. Include README.md,
   Licence.txt, CITATION.cff, CHANGELOG.md and SHA256SUMS.txt. Do not upload the
   wrapper directory as an extra nested PorousLTNE folder.
3. Remove obsolete tracked source/tests that are absent from this package only
   after reviewing them. In particular do not leave old cross-language fixtures
   active beside this MATLAB-only distribution. Preserve repository administration
   files and unrelated author work. Prior commits and the v0.2.0 tag remain intact.
4. Commit the update, then create a NEW tag v0.2.1-rc1 at that exact commit.
   The rc designation is retained because it is the actual tested code version.
   Mark the GitHub release as a pre-release; do not overwrite v0.2.0.
5. Attach the source ZIP, MATLAB_evidence ZIP and their SHA256SUMS_RELEASE.txt.
   Add every asset before publishing if immutable releases are enabled.
6. Record the published release URL, full 40-character commit SHA and source ZIP
   checksum in manuscript metadata C1/C2. Link documentation at that tag in C7.
   The automatically generated GitHub source ZIP is a different archive and has
   a different checksum from the manually attached source ZIP.
7. Preserve the published tag. Future changes require a new version/tag. If a
   stable v0.2.1 is desired later, update metadata consistently and verify that
   release; do not merely rename this archive and claim a different tested version.

The evidence asset contains original author-produced MATLAB files. Its complete
report embeds the tested runtime, hardware and parameters. The manuscript and
reviewer-response Word files are supplied separately and are not release assets.
A public release has not been created automatically by preparing this package.
