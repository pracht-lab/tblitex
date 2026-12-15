# This file is part of tblitex.
# SPDX-Identifier: LGPL-3.0-or-later
#
# tblitex is free software: you can redistribute it and/or modify it
# under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# tblitex is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with tblitex.  If not, see <https://www.gnu.org/licenses/>.

project(
  'tblitex',
  ['c', 'fortran'],
  version: '0.0.1',
  license: 'LGPL-3.0-or-later',
  meson_version: '>=1.1.0',
  default_options: [
    'buildtype=debugoptimized',
    'default_library=both',
  ],
)

fc = meson.get_compiler('fortran')
fc_id = fc.get_id()

if fc_id == 'gcc'
  add_project_arguments(
    '-ffree-line-length-none',
    '-fbacktrace',
    language: 'fortran',
  )
endif

static_build = get_option('static')

# Link subprojects (tblite, …) as static archives without the fully-static
# `-static` syslib linking.  A fully static build (-Dstatic) implies it.
link_deps_static = static_build or get_option('static-deps')

# ── Static-binary link arguments ─────────────────────────────────────────────
# Injected globally so they propagate to every link step (library + executable),
# including subproject executables (e.g. the tblite app built alongside ours).
# add_global_link_arguments reaches subprojects but is only legal from the
# top-level project, hence the is_subproject() fallback.
# Strategy follows the crest meson setup (config/meson.build there).
if static_build
  _static_link_args = []
  _static_link_langs = ['fortran']
  if fc_id == 'gcc'
    # Full static: bundles glibc, libgfortran, libgomp, LAPACK runtime.
    # Requires the static system archives (glibc-static, libgfortran-static).
    _static_link_args = ['-static']
    _static_link_langs = ['fortran', 'c']

  elif fc_id == 'intel'
    # -static-intel        : statically links Intel runtime (ifcore, imf, svml)
    # -qopenmp-link=static : statically links Intel OpenMP (libiomp5)
    # -static              : forces all -l flags (including MKL) to resolve to .a
    _static_link_args = ['-static-intel', '-qopenmp-link=static', '-static']

  elif fc_id == 'intel-llvm'
    # -static only: with LIBRARY_PATH including the Intel compiler lib dir,
    # the linker finds libifcore.a/libimf.a/libiomp5.a directly.
    # --allow-multiple-definition suppresses libifcore.a vs libifcoremt.a
    # duplicate-symbol conflicts when -qopenmp and -fopenmp link args from
    # different subprojects meet (same workaround as in crest).
    _static_link_args = ['-static', '-Wl,--allow-multiple-definition']
  endif

  if _static_link_args.length() > 0
    if meson.is_subproject()
      add_project_link_arguments(_static_link_args, language: _static_link_langs)
    else
      add_global_link_arguments(_static_link_args, language: _static_link_langs)
    endif
  endif
endif

# ── OpenMP ───────────────────────────────────────────────────────────────────
# ifx (intel-llvm) triggers a Meson bug in dependency('openmp') because its
# preprocessor output lacks the delimiter strings Meson searches for.
# Construct the dependency manually for the Intel compilers instead.
with_omp = get_option('openmp')
_omp_dep = []
if with_omp
  if fc_id in ['intel', 'intel-llvm']
    omp_dep = declare_dependency(
      compile_args: ['-qopenmp'],
      link_args: ['-qopenmp'],
    )
  else
    omp_dep = dependency('openmp', language: 'fortran')
  endif
  _omp_dep = [omp_dep]
endif

# ── Static MKL archives (Intel + fully static build) ─────────────────────────
# The tblite subproject probes MKL with bare -lmkl_* flags, which `-static`
# resolves to the .a archives, but only if the linker also sees the MKL lib
# dir.  Resolve the three archives explicitly (crest pattern): query the lib
# dir from pkg-config WITHOUT resolving the mkl-sdl dependency (the SDL has no
# static variant), then look up the real .a files.  iomp5 is bundled by
# -static-intel/-qopenmp; -lpthread/-lm/-ldl complete the MKL requirements.
_mkl_static_dep = []
if static_build and fc_id in ['intel', 'intel-llvm']
  _pc = find_program('pkg-config', required: false)
  _mkl_libdir = ''
  if _pc.found()
    _r = run_command(_pc, '--variable=libdir', 'mkl-sdl', check: false)
    if _r.returncode() == 0
      _mkl_libdir = _r.stdout().strip()
    endif
  endif
  if _mkl_libdir != ''
    _mkl_parts = []
    foreach lib : ['mkl_intel_lp64', 'mkl_intel_thread', 'mkl_core']
      _l = fc.find_library(lib, dirs: [_mkl_libdir], required: false, static: true)
      if _l.found()
        _mkl_parts += [_l]
      endif
    endforeach
    if _mkl_parts.length() == 3
      _mkl_static_dep = [declare_dependency(
        dependencies: _mkl_parts,
        link_args: ['-lpthread', '-lm', '-ldl'],
      )]
    endif
  endif
  if _mkl_static_dep.length() == 0
    warning('Static MKL archives not found (pkg-config mkl-sdl); relying on '
      + 'the -lmkl_* flags from tblite resolving statically under -static. '
      + 'Source setvars.sh if the link fails.')
  endif
endif

# libgfortran.a references quadmath_* symbols; the GFortran driver would add
# -lquadmath automatically, but meson links with the C driver in mixed
# projects, so add it explicitly for static GCC builds.
_quadmath_dep = []
if static_build and fc_id == 'gcc'
  _qm = fc.find_library('quadmath', required: false, static: true)
  if _qm.found()
    _quadmath_dep = [_qm]
  endif
endif

_static_extra_deps = _omp_dep + _mkl_static_dep + _quadmath_dep

# ---- Dependencies ----

tblite_dep = dependency(
  'tblite',
  fallback: ['tblite', 'tblite_dep'],
  required: true,
  static: link_deps_static,
  default_options: ['openmp=' + with_omp.to_string()],
)

# ── MPI (optional) ──────────────────────────────────────────────────────────
# ifx triggers a Meson bug in dependency('mpi'): Meson finds the mpif90
# wrapper (gfortran) instead of mpiifx, injecting a gfortran-compiled mpi.mod
# that ifx cannot read.  Work around by querying mpiifx directly.
with_mpi = false
if get_option('mpi')
  if fc_id == 'intel-llvm'
    _mpiifx = find_program('mpiifx', required: true)
    _r = run_command(_mpiifx, '-show', check: false)
    _mpi_cargs = []
    _mpi_largs = []
    foreach f : _r.stdout().strip().split()
      _f = f.replace('"', '')
      if _f.startswith('-I')
        _mpi_cargs += [_f]
      elif _f.startswith('-L') or _f.startswith('-l')
        _mpi_largs += [_f]
      endif
    endforeach
    mpi_dep = declare_dependency(
      compile_args: _mpi_cargs,
      link_args: _mpi_largs,
    )
    with_mpi = true
  else
    mpi_dep = dependency('mpi',
      language: 'fortran',
      required: true,
    )
    with_mpi = mpi_dep.found()
  endif
endif
if with_mpi
  add_project_arguments('-DWITH_MPI', language: 'fortran')
  if static_build
    warning('Fully static MPI binaries are not supported; '
      + 'build the MPI app in a separate dynamic build directory.')
  endif
endif

_mpi_dep = with_mpi ? [mpi_dep] : []

# ── MKL detection (for -T/--threads control in the apps) ───────────────────
# Intel compilers link MKL transitively through tblite (lapack=auto → mkl);
# define WITH_MKL so the apps can call mkl_set_num_threads.  The bare link
# check fails for Intel without -qmkl, so short-circuit on the compiler id.
if fc_id in ['intel', 'intel-llvm'] \
    or fc.links('external mkl_set_num_threads; call mkl_set_num_threads(1); end', name: 'mkl_set_num_threads')
  add_project_arguments('-DWITH_MKL', language: 'fortran')
endif

# ---- Library ----

srcs = []
subdir('src/dc')
subdir('src/excited')
subdir('src/gfn0')
subdir('src/hessians')

if link_deps_static
  tblitex_lib = static_library(
    meson.project_name(),
    sources: srcs,
    dependencies: [tblite_dep] + _mpi_dep + _static_extra_deps,
    link_language: 'fortran',
  )
else
  tblitex_lib = library(
    meson.project_name(),
    sources: srcs,
    dependencies: [tblite_dep] + _mpi_dep + _static_extra_deps,
    link_language: 'fortran',
  )
endif

tblitex_dep = declare_dependency(
  link_with: tblitex_lib,
  include_directories: tblitex_lib.private_dir_include(),
  dependencies: [tblite_dep] + _static_extra_deps,
)

# ---- App and tests ----

subdir('app')
subdir('test')

# ---- Summary ----

summary({
  'Fortran compiler': '@0@ @1@'.format(fc_id, fc.version()),
  'Build type': get_option('buildtype'),
  'Static binary': static_build,
  'Static subprojects': link_deps_static,
  'OpenMP': with_omp,
  'Static MKL archives': _mkl_static_dep.length() > 0,
  'MPI': with_mpi,
}, section: 'tblitex build configuration')
