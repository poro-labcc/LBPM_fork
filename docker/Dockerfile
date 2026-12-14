ARG UBUNTU_SNAPSHOT=20250501T000000Z
FROM nvidia/cuda:11.2.2-devel-ubuntu20.04@sha256:65879f7299f35cd232f3b54e24081d569db2be1f31820728aef8a44240a305a8 AS builder

ARG UBUNTU_SNAPSHOT
ARG BUILD_JOBS=4

RUN rm -f /etc/apt/sources.list.d/*.list && \
    echo "deb [check-valid-until=no] https://snapshot.ubuntu.com/ubuntu/${UBUNTU_SNAPSHOT}/ focal main universe" > /etc/apt/sources.list && \
    echo "deb [check-valid-until=no] https://snapshot.ubuntu.com/ubuntu/${UBUNTU_SNAPSHOT}/ focal-updates main universe" >> /etc/apt/sources.list && \
    echo "deb [check-valid-until=no] https://snapshot.ubuntu.com/ubuntu/${UBUNTU_SNAPSHOT}/ focal-security main universe" >> /etc/apt/sources.list && \
    apt-get update && \
    DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
        build-essential gfortran cmake git wget ca-certificates \
        libhdf5-dev zlib1g-dev \
        libnuma-dev libibverbs-dev librdmacm-dev libpmi2-0-dev && \
    rm -rf /var/lib/apt/lists/*

WORKDIR /home/lbpm/sources

RUN wget --https-only -O ucx-1.16.0.tar.gz \
        https://github.com/openucx/ucx/releases/download/v1.16.0/ucx-1.16.0.tar.gz && \
    echo 'f73770d3b583c91aba5fb07557e655ead0786e057018bfe42f0ebe8716e9d28c  ucx-1.16.0.tar.gz' | sha256sum -c - && \
    tar -xzf ucx-1.16.0.tar.gz && \
    cd ucx-1.16.0 && \
    ./contrib/configure-release --prefix=/opt/ucx --libdir=/opt/ucx/lib \
        --with-cuda=/usr/local/cuda --with-verbs=/usr --with-rdmacm=/usr \
        --with-march=x86-64 --enable-mt --enable-logging --disable-static && \
    make -j"${BUILD_JOBS}" && make install

ENV LD_LIBRARY_PATH="/opt/ucx/lib:${LD_LIBRARY_PATH}"

RUN wget --https-only -O openmpi-4.1.8.tar.gz \
        https://download.open-mpi.org/release/open-mpi/v4.1/openmpi-4.1.8.tar.gz && \
    echo 'fb41086bbed9300baa2f3d7572491facfe5257412fa524ec5a396aa9101d5c62  openmpi-4.1.8.tar.gz' | sha256sum -c - && \
    tar -xzf openmpi-4.1.8.tar.gz && \
    cd openmpi-4.1.8 && \
    ./configure --prefix=/opt/mpi --with-cuda=/usr/local/cuda \
        --with-ucx=/opt/ucx --with-pmi=/usr \
        --with-pmi-libdir=/usr/lib/x86_64-linux-gnu --with-slurm && \
    make -j"${BUILD_JOBS}" && make install

ENV PATH="/opt/mpi/bin:${PATH}"
ENV LD_LIBRARY_PATH="/opt/mpi/lib:${LD_LIBRARY_PATH}"

COPY . /home/lbpm/source/

RUN git -C /home/lbpm/source rev-parse HEAD > /home/lbpm/LBPM_REVISION

WORKDIR /home/lbpm/build-cpu
RUN cmake /home/lbpm/source \
        -D CMAKE_INSTALL_RPATH=/lbpm/cpu/lib \
        -D CMAKE_BUILD_TYPE=Release \
        -D LIB_TYPE=SHARED \
        -D CMAKE_POSITION_INDEPENDENT_CODE=ON \
        -D CMAKE_C_COMPILER=mpicc \
        -D CMAKE_CXX_COMPILER=mpicxx \
        -D CMAKE_CXX_STANDARD=14 \
        -D MPIEXEC_EXECUTABLE=/opt/mpi/bin/mpiexec \
        -D USE_TIMER=0 -D USE_NETCDF=0 -D USE_SILO=0 \
        -D USE_HDF5=1 \
        -D HDF5_DIRECTORY=/usr/lib/x86_64-linux-gnu/hdf5/serial \
        -D USE_CUDA=0 && \
    make -j"${BUILD_JOBS}" && make install

ENV LIBRARY_PATH="/usr/local/cuda/lib64:${LIBRARY_PATH}"
WORKDIR /home/lbpm/build-gpu
RUN cmake /home/lbpm/source \
        -D CMAKE_INSTALL_RPATH=/lbpm/gpu/lib \
        -D CMAKE_BUILD_TYPE=Release \
        -D LIB_TYPE=SHARED \
        -D CMAKE_POSITION_INDEPENDENT_CODE=ON \
        -D CMAKE_C_COMPILER=mpicc \
        -D CMAKE_CXX_COMPILER=mpicxx \
        -D CMAKE_CXX_STANDARD=14 \
        -D MPIEXEC_EXECUTABLE=/opt/mpi/bin/mpiexec \
        -D USE_TIMER=0 -D USE_NETCDF=0 -D USE_SILO=0 \
        -D USE_HDF5=1 \
        -D HDF5_DIRECTORY=/usr/lib/x86_64-linux-gnu/hdf5/serial \
        -D USE_CUDA=1 \
        -D CMAKE_CUDA_FLAGS="\
            -gencode=arch=compute_35,code=sm_35 \
            -gencode=arch=compute_37,code=sm_37 \
            -gencode=arch=compute_50,code=sm_50 \
            -gencode=arch=compute_52,code=sm_52 \
            -gencode=arch=compute_53,code=sm_53 \
            -gencode=arch=compute_60,code=sm_60 \
            -gencode=arch=compute_61,code=sm_61 \
            -gencode=arch=compute_62,code=sm_62 \
            -gencode=arch=compute_70,code=sm_70 \
            -gencode=arch=compute_72,code=sm_72 \
            -gencode=arch=compute_75,code=sm_75 \
            -gencode=arch=compute_80,code=sm_80 \
            -gencode=arch=compute_86,code=sm_86" && \
    make -j"${BUILD_JOBS}" && make install

RUN mkdir -p /home/lbpm/runtime/cpu/lib /home/lbpm/runtime/gpu/lib && \
    cp /home/lbpm/build-cpu/bin/* /home/lbpm/runtime/cpu/ && \
    cp /home/lbpm/build-gpu/bin/* /home/lbpm/runtime/gpu/ && \
    cp -a /home/lbpm/build-cpu/lib/liblbpm-wia.so* /home/lbpm/runtime/cpu/lib/ && \
    cp -a /home/lbpm/build-gpu/lib/liblbpm-wia.so* /home/lbpm/runtime/gpu/lib/ && \
    find /home/lbpm/runtime -maxdepth 2 -type f \( -name 'Test*' -o -name 'test*' \) -delete && \
    find /home/lbpm/runtime -type f -exec strip --strip-unneeded {} + && \
    rm -rf /opt/mpi/include /opt/mpi/share/man \
        /opt/ucx/include /opt/ucx/share/man

FROM nvidia/cuda:11.2.2-base-ubuntu20.04@sha256:86202aceb9658429dde28dc072fe71b85749a9ffe81c09b711640fd4d6986576 AS runtime

ARG UBUNTU_SNAPSHOT

RUN rm -f /etc/apt/sources.list.d/*.list && \
    echo "deb [check-valid-until=no] https://snapshot.ubuntu.com/ubuntu/${UBUNTU_SNAPSHOT}/ focal main universe" > /etc/apt/sources.list && \
    echo "deb [check-valid-until=no] https://snapshot.ubuntu.com/ubuntu/${UBUNTU_SNAPSHOT}/ focal-updates main universe" >> /etc/apt/sources.list && \
    echo "deb [check-valid-until=no] https://snapshot.ubuntu.com/ubuntu/${UBUNTU_SNAPSHOT}/ focal-security main universe" >> /etc/apt/sources.list && \
    apt-get update && \
    DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
        libstdc++6 libgfortran5 libhdf5-103 zlib1g \
        libnuma1 libibverbs1 ibverbs-providers librdmacm1 libpmi2-0 && \
    rm -rf /var/lib/apt/lists/* && \
    useradd --create-home --home-dir /home/lbpm --shell /bin/bash lbpm && \
    mkdir /work && chown lbpm:lbpm /work

COPY --from=builder /opt/ucx/ /opt/ucx/
COPY --from=builder /home/lbpm/LBPM_REVISION /lbpm/LBPM_REVISION
COPY --from=builder /opt/mpi/ /opt/mpi/
COPY --from=builder /home/lbpm/runtime/cpu/ /lbpm/cpu/
COPY --from=builder /home/lbpm/runtime/gpu/ /lbpm/gpu/

ENV PATH="/opt/mpi/bin:/opt/ucx/bin:${PATH}"
ENV LD_LIBRARY_PATH="/opt/mpi/lib:/opt/ucx/lib:${LD_LIBRARY_PATH}"
ENV OMPI_MCA_opal_warn_on_missing_libcuda=0

RUN test -f /opt/ucx/lib/ucx/libuct_cuda.so && \
    ompi_info --parsable --param pml ucx | grep -F 'mca:pml:ucx:' && \
    ompi_info --parsable --param pmix s2 | grep -F 'mca:pmix:s2:' && \
    ucx_info -v

WORKDIR /work
USER lbpm
ENTRYPOINT []
CMD ["/bin/bash"]
