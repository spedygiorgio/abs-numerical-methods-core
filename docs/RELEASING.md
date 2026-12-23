# How to publish a version

1. **Version number.** It is written in four files, which must agree: `cpp/CMakeLists.txt` (`project`),
   `cpp/include/abspack.h` (`ABSP_VERSION_*`), `python/pyproject.toml` (without `.dev0`) and `CITATION.cff` (`version`, with the day of the release in
   `date-released`). `cpp/tests/test_c_api.c` checks the number returned by the library.
2. **C interface.** Within 2.x functions may only be added (`docs/C_API.md`). A new function goes in
   `cpp/abi/abspack-2.symbols` too, and raises the minor number.
3. **`CHANGELOG.md`**: add the section of the new version.
4. **Checks.** The workflow `library` must be green on `main` for all the systems.
5. **Zenodo, only the first time, before the release.** Sign in to <https://zenodo.org> with GitHub, open
   <https://zenodo.org/account/settings/github/>, press "Sync now" and switch this repository on. Zenodo archives
   only the releases made after this.
6. **Release.** On GitHub: Releases, "Draft a new release", new tag `X.Y.Z` (without "v") on `main`, the
   section of `CHANGELOG.md` as text, "Publish release". Zenodo then archives it and assigns the DOI.
7. **DOI.** Zenodo gives one DOI to each version and one to all the versions together. Put the second in
   `CITATION.cff` (`doi:`) and in the README: it always leads to the latest version.

A DOI cannot be deleted, and the files of an archived version do not change. Zenodo receives the archive made by
GitHub: what must stay out of it is listed in `.gitattributes` (`export-ignore`). To see what goes in:

```
git archive HEAD | tar -t
```

If Zenodo reports an error, it is usually in `CITATION.cff`: the message is on the Zenodo page of step 5.
