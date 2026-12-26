#!/bin/bash
# Downloads and extracts the reference data of the test suite (test_data/).
# Source: the GitHub release "test-data" of mcfost (one file per version, published by
# publish_test_data.py), then Google Drive (TEST_DATA_ID, versions published before
# December 2026) if GitHub fails. An existing valid copy of the tarball (CI cache,
# earlier download) is used without downloading.
set -e

TEST_DATA_FILE="test_data_cdcd08d3881468ab5c6de46fff4652bb754b1de1_25_12_2026.tgz"
TEST_DATA_ID=""
TEST_DATA_REPO="cpinte/mcfost"

github_url="https://github.com/${TEST_DATA_REPO}/releases/download/test-data/${TEST_DATA_FILE}"
drive_url="https://drive.usercontent.google.com/download?export=download&id=${TEST_DATA_ID}&confirm=t"

download() { # <url>
    if command -v curl &> /dev/null; then
        curl -f -L --retry 3 --retry-delay 5 --connect-timeout 20 -o "${TEST_DATA_FILE}" "$1"
    elif command -v wget &> /dev/null; then
        wget -nv --tries=3 -O "${TEST_DATA_FILE}" "$1"
    else
        echo "ERROR: curl or wget is needed" ; return 1
    fi
}

# a valid gzip archive (a failed download can leave an HTML page)
valid() { [ -s "${TEST_DATA_FILE}" ] && gzip -t "${TEST_DATA_FILE}" 2> /dev/null ; }

if valid; then
    echo "Using the existing ${TEST_DATA_FILE}"
else
    echo "Downloading ${TEST_DATA_FILE} from GitHub"
    if ! { download "${github_url}" && valid ; }; then
        rm -f "${TEST_DATA_FILE}"
        [ -n "${TEST_DATA_ID}" ] || { echo "ERROR: download of ${TEST_DATA_FILE} failed" ; exit 1 ; }
        echo "GitHub failed, downloading ${TEST_DATA_FILE} from Google Drive"
        download "${drive_url}" && valid || \
            { rm -f "${TEST_DATA_FILE}" ; echo "ERROR: download of ${TEST_DATA_FILE} failed" ; exit 1 ; }
    fi
fi

rm -rf test_data
tar xzf "${TEST_DATA_FILE}"


#Previous versions:
#test_data_04d7edb4222237385df3247d84aa9819ecd844bc_31_10_2026.tgz until 26/12/2026
#test_data_87c1d27b35eda13bbd028978427b0a28af6ac131_28_10_2026.tgz until 31/10/2026
#test_data_c5e7889ace157f1d440c2a5f56c8a27f7622b069_26_10_2026.tgz until 28/10/2026
#test_data_7ffa5623ce83a717f3c7302f810e7ae3be3d916d_26_10_2026.tgz until 26/10/2026
#test_data_e33ad4591acbca8ab90c51a8dcf66b52e34d0d08_20_10_2026.tgz until 26/10/2026
#test_data_5580d37651d9bf2988994eb6f9cc539abc8c2561_16_10_2026.tgz until 20/10/2026
#test_data_5498a2a52a99fe085078f2c79c833d762464b0b9_21_08_2026.tgz until 16/10/2026
#test_data_0c484a1a905c13bea4c3bc0494ba288daddbe779.tgz until 21/08/2026
#test_data_b17a7fd4bce16a7c2befe713f6dd91773c057740.tar.gz
#"test_data_ca20c69767a8d3bc8da2831d258424b4ae851ab3.tgz"
