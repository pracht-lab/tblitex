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

mstore_dep = dependency(
  'mstore',
  version: '>=0.3.0',
  fallback: ['mstore', 'mstore_dep'],
  required: not meson.is_subproject(),
  default_options: [
    'default_library=static',
  ],
)
if not mstore_dep.found()
  subdir_done()
endif

tester = executable(
  'tester',
  sources: files(
    'main.f90',
    'test_dc_xtb.f90',
    'test_excited.f90',
    'test_gfn0_xtb.f90',
    'test_hessian.f90',
  ),
  dependencies: [tblitex_dep, mstore_dep],
  link_language: 'fortran',
)

test('dc-xtb', tester, args: 'dc-xtb', suite: 'unit')
test('excited', tester, args: 'excited', suite: 'unit')
test('gfn0-xtb', tester, args: 'gfn0-xtb', suite: 'unit')
test('hessian', tester, args: 'hessian', suite: 'unit')
