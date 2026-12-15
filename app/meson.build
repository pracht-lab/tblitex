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

exe_args = []
if fc_id == 'gcc'
  exe_args += '-fall-intrinsics'
endif

tblitex_exe = executable(
  'tblitex',
  sources: files('main.F90', 'md.f90', 'mempeak.c'),
  dependencies: tblitex_dep,
  fortran_args: exe_args,
  link_language: 'fortran',
)

if with_mpi
  executable(
    'tblitex-mpi',
    sources: files('main_mpi.F90', 'mempeak.c'),
    dependencies: [tblitex_dep] + _mpi_dep,
    fortran_args: exe_args,
    link_language: 'fortran',
  )
endif
