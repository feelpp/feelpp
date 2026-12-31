from spack_repo.builtin.packages.mumps.package import Mumps as BuiltinMumps

from spack.package import filter_file


class Mumps(BuiltinMumps):
    """Keep the MPI Fortran link flags on macOS shared builds."""

    def write_makefile_inc(self):
        super().write_makefile_inc()
        if self.spec.satisfies("platform=darwin +mpi +shared"):
            # Open MPI's mpifort supplies the namespace flags needed for
            # MPI_IN_PLACE in the distributed RHS map. Providers without
            # MPIFC still set FC to their Fortran wrapper in this makefile.
            filter_file(
                r"^AR=.+? -dynamiclib ",
                "AR=$(or $(MPIFC),$(FC)) -dynamiclib ",
                "Makefile.inc",
            )
