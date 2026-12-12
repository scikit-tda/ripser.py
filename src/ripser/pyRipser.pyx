# distutils: language = c++
# cython: freethreading_compatible = True

cimport numpy as np
cimport ripser.pyRips as pyRips
import cython

@cython.boundscheck(False)
@cython.wraparound(False)
def doRipsFiltrationDM(np.ndarray[float,ndim=1,mode="c"] DParam not None, int maxHomDim, float thresh=-1, int coeff=2, bint do_cocycles=0):

	cdef int N = DParam.shape[0]
	cdef float* D = &DParam[0]
	cdef pyRips.ripserResults res

	# Run without the GIL so other threads can run meanwhile. ripser() passes
	# arrays it made for this call, and the C++ code only reads them.
	with nogil:
		res = pyRips.rips_dm(D, N, coeff, maxHomDim, thresh, do_cocycles)

	return res

@cython.boundscheck(False)
@cython.wraparound(False)
def doRipsFiltrationDMSparse(np.ndarray[int,ndim=1,mode="c"] I not None, np.ndarray[int,ndim=1,mode="c"] J not None, np.ndarray[float,ndim=1,mode="c"] V not None, int N, int maxHomDim, float thresh=-1, int coeff=2, bint do_cocycles=0):

	cdef int NEdges = I.size
	cdef int* I_ptr = &I[0]
	cdef int* J_ptr = &J[0]
	cdef float* V_ptr = &V[0]
	cdef pyRips.ripserResults res

	with nogil:
		res = pyRips.rips_dm_sparse(I_ptr, J_ptr, V_ptr, NEdges, N, coeff, maxHomDim, thresh, do_cocycles)

	return res
