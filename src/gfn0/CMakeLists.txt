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

set(dir "${CMAKE_CURRENT_SOURCE_DIR}")

list(
  APPEND srcs
  "${dir}/data.f90"
  "${dir}/h0spec.f90"
  "${dir}/srb.f90"
  "${dir}/repulsion.f90"
  "${dir}/solvation.f90"
  "${dir}/eeq.f90"
  "${dir}/calculator.f90"
  "${dir}/d4.f90"
  "${dir}/h0.f90"
  "${dir}/singlepoint.f90"
)

set(srcs "${srcs}" PARENT_SCOPE)
