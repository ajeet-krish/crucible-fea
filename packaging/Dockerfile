FROM ubuntu:24.04 AS builder

RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    cmake \
    libomp-dev \
    libeigen3-dev \
    zlib1g-dev \
    ca-certificates \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /src
COPY . .

RUN cmake -B build -DCMAKE_BUILD_TYPE=Release -DCRUCIBLE_BUILD_TESTS=OFF && \
    cmake --build build --parallel

FROM ubuntu:24.04

RUN apt-get update && apt-get install -y --no-install-recommends \
    libomp5 \
    zlib1g \
    gmsh \
    python3 \
    ca-certificates \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /src/build/crucible /usr/local/bin/crucible
COPY --from=builder /src/SKILL.md /usr/local/share/crucible/SKILL.md
COPY --from=builder /src/schema /usr/local/share/crucible/schema

ENTRYPOINT ["crucible"]
