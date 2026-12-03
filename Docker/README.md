# Docker container

## Interactive setup and analysis

Once published, the v7.5.0 image contains Earl Grey and its dependencies, but no Dfam partitions. Bind
the host directory containing your genome to `/data`, start an interactive
shell, and download the partitions before running an analysis. Replace
`/path/to/your/data` with the absolute path to your existing data directory:

```bash
docker run -it -v "/path/to/your/data:/data" \
  --entrypoint /bin/bash tobybaril/earlgrey:7.5.0-nodfam

# Inside the container:
download_dfam.py
cd /data
earlGrey -g /data/GENOME.fasta -s mySpecies -o /data/ -t 8
exit
```

Choose the required Dfam 4.0 partitions in the interactive downloader. They can
be large. `/data/GENOME.fasta` refers to `GENOME.fasta` in the bound host
directory, and results written to `/data` remain on the host. The image runs as
root by default, so files written into the bind mount may be owned by root.

The downloaded partitions are stored in the container, not in the `/data`
bind mount. After exiting, restart the same container to reuse them:

```bash
docker ps -a
docker start -ai CONTAINER_ID
```

Replace `CONTAINER_ID` with the ID of the configured container. Do not remove
that container if you intend to reuse its partitions. Alternatively, save it as
a local image:

```bash
docker commit CONTAINER_ID earlgrey:7.5.0-configured
```

The configured image is local, not the public `-nodfam` image; repeat the
setup when switching to a new release. A writable persistent mount for the
FamDB library directory is another option.

## Running with local files

The `-v` option binds a host directory into the container. In these examples,
the current host directory is available as `/data`; place `GENOME.fasta` there
and output files will appear there too. To use another existing directory,
replace `$(pwd)` with its absolute path.

Run an analysis directly:

```bash
docker run --rm -v "$(pwd):/data" earlgrey:7.5.0-configured \
  earlGrey -g /data/GENOME.fasta -s mySpecies -o /data/ -t 8
```

Or open an interactive shell and run commands inside the container:

```bash
docker run --rm -it -v "$(pwd):/data" \
  --entrypoint /bin/bash earlgrey:7.5.0-configured
# Inside the container:
cd /data
earlGrey -g /data/GENOME.fasta -s mySpecies -o /data/ -t 8
exit
```

`--rm` removes the container after it exits, not the configured image or files
written to the bound host directory.

## Building from source

For development or testing local changes, build from the repository root:

```bash
docker build -f Docker/Dockerfile -t earlgrey:local .
docker run --rm earlgrey:local earlGrey -h
```

## Publishing releases

To publish stable releases automatically, set the repository Actions secrets
`DOCKERHUB_USERNAME` and `DOCKERHUB_TOKEN` to a Docker Hub account and token
with permission to push its `earlgrey` repository. Publishing a non-prerelease
GitHub release tagged `vX.Y.Z` builds and smoke-tests that exact tag before
pushing `X.Y.Z-nodfam` and `latest-nodfam`. The tag version must match
`conda/meta.yaml`. A tag push alone does not publish an image.
