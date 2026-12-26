#!/bin/bash -e

# shellcheck disable=all

filename="qmmm_benchmark_suite-ad891cd.tar.gz"
url="https://codeload.github.com/bioexcel/qmmm_benchmark_suite/tar.gz/ad891cd"
sha256="5ca1a78c009c8822e80b9913c1726f9afaa9d92757731ba6437540a6a7595f6b"

get_checksum_cmd() {
  local __os=$(uname)
  local __chksum="sha256sum"
  case $__os in
    "Darwin" | "FreeBSD" | "DragonFly" | "AIX")
      __chksum='shasum -a 256'
      ;;
    "OpenBSD")
      __chksum='sha256'
      ;;
    *)
      __chksum='sha256sum'
      ;;
  esac
  echo "$__chksum"
}

checksum() {
  local __sha256="$1"
  local __filename="$2"
  local __shasum_command=$(get_checksum_cmd)
  echo "$__sha256  $__filename" | ${__shasum_command} --check
}

__command="wget --quiet --show-progress ${url} -O ${filename}"
echo "${__command}"
# download
if ! eval "${__command}"; then
  echo "ERROR: failed to download ${__url}"
  exit 1
fi
# checksum
if checksum "${sha256}" "${filename}"; then
  echo "Checksum of ${filename} Ok"
else
  rm -vf "${filename}"
  echo "ERROR: Checksum of ${filename} could not be verified, abort."
  exit 1
fi
