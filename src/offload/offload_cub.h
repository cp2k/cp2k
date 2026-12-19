/*----------------------------------------------------------------------------*/
/*  CP2K: A general program to perform molecular dynamics simulations         */
/*  Copyright 2000-2026 CP2K developers group <https://cp2k.org>              */
/*                                                                            */
/*  SPDX-License-Identifier: BSD-3-Clause                                     */
/*----------------------------------------------------------------------------*/
#ifndef OFFLOAD_CUB_H
#define OFFLOAD_CUB_H

#if defined(__OFFLOAD_CUDA)
#include <cub/block/block_reduce.cuh>
namespace offload_cub = cub;
#elif defined(__OFFLOAD_HIP)
#include <hipcub/hipcub.hpp>
namespace offload_cub = hipcub;
#endif

#endif // OFFLOAD_CUB_H
