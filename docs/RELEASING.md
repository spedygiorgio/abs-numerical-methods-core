# How to publish a version

1. **Version number.** It is written in four files, which must agree: `cpp/CMakeLists.txt` (`project`),
   `cpp/include/abspack.h` (`ABSP_VERSION_*`), `rust/Cargo.toml` (`version`) and `CITATION.cff` (`version`, with the day
   of the release in `date-released`). `cpp/tests/test_c_api.c` checks the number returned by the library.
2. **C interface.** Within 2.x functions may only be added (`docs/C_API.md`). A new function goes in
   `cpp/abi/abspack-2.symbols` too, and raises the minor number.
3. **`CHANGELOG.md`**: complete the section of the new version. Remove "not yet released" from its title, from the `README.md`,
   from `docs/C_API.md` and from `site/`.
4. **Checks.** The workflows `library` and `library-macos` must be green on `main`. The second is often
   cancelled because GitHub has no macOS machine free: start it again until it really runs. The C test of the previous version,
   compiled with its own header, must pass with the new library, except for the check of the version number:
   `git archive 2.1.0 cpp/include cpp/tests | tar -x -C <folder>`.
5. **Zenodo, only the first time, before the release.** Sign in to <https://zenodo.org> with GitHub, open
   <https://zenodo.org/account/settings/github/>, press "Sync now" and switch this repository on. Zenodo archives
   only the releases made after this.
6. **Release.** On GitHub: Releases, "Draft a new release", new tag `X.Y.Z` (without "v") on `main`, the
   section of `CHANGELOG.md` as text, "Publish release". Zenodo then archives it and assigns the DOI.
7. **DOI.** Zenodo gives one DOI to each version and one to all the versions together. `CITATION.cff` and the
   README hold the second, 10.5281/zenodo.25554865, which does not change: only the DOI of the single version in
   the README has to be updated.
8. **Python and R packages, always with the same number.** A release of the library, of the Python package and of the R package
   carries the same tag, also when only one of them has changed. They are in other repositories ([Python](https://github.com/spedygiorgio/abs-numerical-methods-python),
   [R](https://github.com/spedygiorgio/abs-numerical-methods-rstat)) and compile this library at a fixed commit: move them to the new
   tag, as their READMEs explain under "Building" and "Development", then publish their own releases.
9. **Rust package**, after the release of step 6. It is in `rust/` and takes its version from `rust/Cargo.toml`. With the
   tag checked out, or `main` if only documents have changed since:

   ```
   cd rust
   ./package.sh            # check only: nothing is sent
   cargo login             # asks for a token of https://crates.io/settings/tokens
   ./package.sh publish
   cargo logout
   ```

   On Windows use Git Bash; the Visual Studio C++ tools are needed. The account must have a verified e-mail address. The token
   needs the scope `publish-new` for the first version and `publish-update` for the others. A published version cannot be
   replaced or deleted, only withdrawn (`cargo yank`). Then check that <https://docs.rs/abspack> shows the new version.

A DOI cannot be deleted, and the files of an archived version do not change. Zenodo receives the archive made by
GitHub: what must stay out of it is listed in `.gitattributes` (`export-ignore`). To see what goes in:

```
git archive HEAD | tar -t
```

If Zenodo reports an error, it is usually in `CITATION.cff`: the message is on the Zenodo page of step 5.
