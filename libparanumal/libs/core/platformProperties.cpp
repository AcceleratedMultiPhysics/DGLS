/*

The MIT License (MIT)

Copyright (c) 2017-2022 Tim Warburton, Noel Chalmers, Jesse Chan, Ali Karakus

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

*/

#include "platform.hpp"

namespace libp {

//initialize occa::properties with common props
void platform_t::DeviceProperties(){

  properties_t& Props = props();

  Props["defines"].asObject();
  Props["includes"].asArray();
  Props["header"].asArray();
  Props["flags"].asObject();

  Props["device"].asObject();
  Props["kernel"].asObject();
  Props["memory"].asObject();

  if(sizeof(dfloat)==4){
    Props["defines/" "dfloat"]="float";
    Props["defines/" "dfloat2"]="float2";
    Props["defines/" "dfloat4"]="float4";
    Props["defines/" "dfloat8"]="float8";
  }
  if(sizeof(dfloat)==8){
    Props["defines/" "dfloat"]="double";
    Props["defines/" "dfloat2"]="double2";
    Props["defines/" "dfloat4"]="double4";
    Props["defines/" "dfloat8"]="double8";
  }

  if(sizeof(pfloat)==4){
    Props["defines/" "pfloat"]="float";
    Props["defines/" "pfloat2"]="float2";
    Props["defines/" "pfloat4"]="float4";
    Props["defines/" "pfloat8"]="float8";
  }
  if(sizeof(pfloat)==8){
    Props["defines/" "pfloat"]="double";
    Props["defines/" "pfloat2"]="double2";
    Props["defines/" "pfloat4"]="double4";
    Props["defines/" "pfloat8"]="double8";
  }

  
  if(sizeof(dlong)==4){
    Props["defines/" "dlong"]="int";
  }
  if(sizeof(dlong)==8){
    Props["defines/" "dlong"]="long long int";
  }

#if OCCA_MAJOR_VERSION >= 2
  // OCCA >= 2.0 no longer includes <occa.hpp> or the C++ std headers (and so
  // <cmath>) in host kernels by default; the kernels rely on them
  if(device.mode()=="Serial" || device.mode()=="OpenMP") {
    Props["kernel/include_occa"] = true;
    Props["serial/include_std"] = true;
  } else {
    // The GPU modes also generate a host launcher, compiled as a serial
    // kernel with the "launcher" sub-properties. Device functions are copied
    // into it, and some use OCCA vector types (e.g. dfloat4 -> double4), so it
    // needs the same headers / 'using namespace occa' as OCCA 1.x gave it
    Props["launcher/kernel/include_occa"] = true;
    Props["launcher/serial/include_std"] = true;
  }
#endif

  if(device.mode()=="Serial") {
    Props["compiler_flags"] += "-O3 ";
    Props["compiler_flags"] += "-g "; //debugging
    Props["defines/OCCA_USE_SERIAL"] = 1;
  }

  if(device.mode()=="CUDA"){ // add backend compiler optimization for CUDA
    Props["compiler_flags"] += "--ftz=true ";
    Props["compiler_flags"] += "--prec-div=false ";
    Props["compiler_flags"] += "--prec-sqrt=false ";
    Props["compiler_flags"] += "--use_fast_math ";
    Props["compiler_flags"] += "--fmad=true "; // compiler option for cuda
    Props["compiler_flags"] += "-Xptxas -dlcm=ca";
    Props["defines/OCCA_USE_CUDA"] = 1;
  }

  if(device.mode()=="OpenCL"){ // add backend compiler optimization for OPENCL
    Props["compiler_flags"] += " -cl-std=CL2.0 ";
    Props["compiler_flags"] += " -cl-strict-aliasing ";
    Props["compiler_flags"] += " -cl-mad-enable ";
    Props["compiler_flags"] += " -cl-no-signed-zeros ";
    Props["compiler_flags"] += " -cl-unsafe-math-optimizations ";
    Props["compiler_flags"] += " -cl-fast-relaxed-math ";
    Props["defines/OCCA_USE_OPENCL"] = 1;
  }

  if(device.mode()=="HIP"){ // add backend compiler optimization for HIP
    Props["compiler_flags"] += " -O3 ";
    Props["compiler_flags"] += " -ffp-contract=fast ";
    Props["compiler_flags"] += " -funsafe-math-optimizations ";
    Props["compiler_flags"] += " -ffast-math ";
    Props["defines/OCCA_USE_HIP"] = 1;
  }

  if(device.mode()=="dpcpp"){ // add backend compiler optimization for DPCPP (SYCL)
    // these replace OCCA's default dpcpp flags, so -fsycl must be kept
    Props["compiler_flags"] += " -O3 ";
    Props["compiler_flags"] += " -fsycl ";
    Props["compiler_flags"] += " -ffast-math ";
    // OCCA's SYCL kernels include CL/sycl.hpp, which is deprecated in oneAPI
    Props["compiler_flags"] += " -Wno-#warnings ";
    Props["defines/OCCA_USE_DPCPP"] = 1;

    // OCCA's SYCL kernels say 'using namespace sycl', so dfloat4 -> double4 is sycl::vec<double,4>, whose x, y, z, w
    // are member functions: the kernels' 'v.x = ...' does not compile (ellipticGradientHex3D, insVelocityGradient...,
    // Aurora 2026-12-20). Map double4 and float4 to plain structs with data members instead (same layout, four
    // consecutive values). Both are needed: the elliptic solvers build every kernel in double and in float
    // (dfloat4 -> double4 or float4, pfloat4 in the multigrid levels); one struct of the build's dfloat size gave the
    // float kernels 32-byte elements on 16-byte float4 buffers (GPU page fault in the pMG eigenvalue estimate).
    // OCCA's preprocessor expands these macros in the kernel source only; CL/sycl.hpp is included before them.
    Props["headers"].asArray();
    Props["headers"] += std::string(
      "#ifndef LIBP_VEC4_STRUCTS\n"
      "#define LIBP_VEC4_STRUCTS\n"
      "struct libp_double4 { double x, y, z, w; };\n"
      "struct libp_float4 { float x, y, z, w; };\n"
      "#endif\n"
      "#define double4 libp_double4\n"
      "#define float4 libp_float4\n");

    // SYCL kernels get no <cmath>: no M_PI, and only the generic log10
    Props["defines/M_PI"] = "3.14159265358979323846";
    Props["defines/log10f"] = "log10";
  }
}

} //namespace libp
