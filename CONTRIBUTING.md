# Contributing to Sinum

Use English Conventional Commits for commits and PR titles. Fill in the organization PR template and preserve the PR title as the merge commit subject.

Run `git submodule update --init --recursive` and follow the [DevOps release guide](https://github.com/Siderust/DevOps/tree/v0.2.0#local-development-and-releases). Commitizen updates the version and changelog, and the shared hook synchronizes the root and firmware fixture lockfiles. Preserve the Commitizen release commit when merging so the tag points to a commit on main.

The tag workflow uploads `sinum` and creates its GitHub Release when crates.io lists the version. To finalize an existing GitHub Release without uploading, dispatch from main with the original tag, the release commit SHA, and GitHub-release-only mode.

Use the Rust version and targets configured in [CI](.github/workflows/ci.yml).
Run the [validation commands](README.md#validation) before opening a PR.
Run the numerical benchmarks locally with
`cargo bench --locked --all-features --bench sinum`. For comparisons, use the
same toolchain, features, workloads and environment on both revisions.

Use a separate Commitizen release PR for the next version. Confirm
registry ownership, publication credentials, and the applicable release
qualification before integrating and tagging that release.

Release preparation and publication rehearsal use Rust 1.99.0 and the pinned
Commitizen installer from DevOps. From a clean release branch at the tip of
`origin/main`, with full history, tags, and Python 3.12 on PATH:

```bash
export TZ=UTC RUSTUP_TOOLCHAIN=1.99.0
bin=$(bash .github/devops/scripts/install-commitizen.sh \
  "${XDG_CACHE_HOME:-$HOME/.cache}/siderust/commitizen-venv")
export PATH="$bin:$PATH"
release_base=$(git rev-parse HEAD)
cz bump --yes --dry-run --check-consistency
cz bump --yes --check-consistency
tag=$(cz version --project --tag)
# Replay with the same tag set as release PR CI.
release_commit=$(git rev-parse "refs/tags/$tag^{commit}")
git tag -d "$tag"
bash .github/devops/scripts/check-release.sh "$release_base" HEAD CHANGELOG.md \
  qualification/firmware/Cargo.toml
git tag "$tag" "$release_commit"
bash .github/devops/scripts/publish-cargo.sh "$tag" "$(git symbolic-ref HEAD)" \
  --dry-run --package sinum
```

Open the release PR with the generated commit subject as its title. Push only
the branch for review. After maintainers merge the original commit intact,
fetch `origin/main` and verify that the tag's commit is reachable from it before
an authorized release maintainer pushes that specific tag.

Sinum is a candidate in the DevOps governance inventory. Trusted App status
and workflow-controlled merges require administrator-led enrollment and a
verified bootstrap. Registry upload uses the `crates-io` environment and its
`CARGO_REGISTRY_TOKEN` secret. Confirm the environment protections, secret
availability and registry ownership before pushing a release tag.
