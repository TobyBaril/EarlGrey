# Docker container

The `-nodfam` image contains Earl Grey and its dependencies, but no downloaded
Dfam partitions. Build the image from the repository root:

```bash
docker build -f Docker/Dockerfile -t earlgrey:local .
docker run --rm earlgrey:local earlGrey -h
```

For a published image, replace `earlgrey:local` below with
`tobybaril/earlgrey:7.4.2-nodfam` once that release has been published.

```bash
docker run -it -v "$(pwd):/data" --entrypoint /bin/bash earlgrey:local
# Inside the container:
cd /data
earlGrey
bash configure_dfam40.sh
```

The downloader installs Dfam 4.0 partitions inside the container. Preserve the
configured container with `docker commit`, or use a writable persistent mount
for the FamDB library directory. The image runs as root by default, so files
written into a bind mount may be owned by root on the host. Dfam partitions can
be large.

To publish stable releases automatically, set the repository Actions secrets
`DOCKERHUB_USERNAME` and `DOCKERHUB_TOKEN` to a Docker Hub account and token
with permission to push its `earlgrey` repository. Publishing a non-prerelease
GitHub release tagged `vX.Y.Z` builds and smoke-tests that exact tag before
pushing `X.Y.Z-nodfam` and `latest-nodfam`. The tag version must match
`conda/meta.yaml`. A tag push alone does not publish an image.
