/*
 ** CRC Kernel code
 **
 ** This code computes a 32-bit ethernet CRC using the "Slice-by-8" Algorithm published by Intel
 */

/* [FIX-OCL-03] was "../combinational-logic/crc/inc/eth_crc32_lut.h", which only resolved inside the old autotools build tree;
 * the header is now staged next to the kernel by the Makefile. */
#include "eth_crc32_lut.h"

/* [VAR-CRC-LUT] Table placement variant (not a fix). Default: the 8 KiB table in __constant memory, as upstream.
 * With CRC_LUT_GLOBAL (make CRC_LUT=global) the host passes the same table as a __global buffer, the placement every other
 * programming model's translation ends up with; used for matched cross-model comparison. */
#ifdef CRC_LUT_GLOBAL
#define LUT(k, i) lut[(k) * 256 + (i)]
#else
#define LUT(k, i) crc32Lookup[k][i]
#endif

__kernel void crc32_slice8(	__global const uint* restrict data, 
		uint length_bytes, 
		const uint length_ints,
		__global uint* restrict res,
		const uint num_items
#ifdef CRC_LUT_GLOBAL
		, __global const uint* restrict lut /* [VAR-CRC-LUT] */
#endif
		) /* [FIX-OCL-34] number of valid work-items (pages); global size is padded to a multiple of DWARF_LS */
{
	__private uint crc;
	__private uchar* currentChar;
	__private uint one,two;
	__private size_t i,j,gid;

	crc = 0xFFFFFFFF;
	gid = get_global_id(0);
	if (gid >= num_items) return; /* [FIX-OCL-34] guard the padded work-items */
	i = gid * length_ints;

	while (length_bytes >= 8) // process eight bytes at once
	{
		one = data[i++] ^ crc;
		two = data[i++];
		crc = LUT(7, one      & 0xFF) ^
			LUT(6, (one>> 8) & 0xFF) ^
			LUT(5, (one>>16) & 0xFF) ^
			LUT(4, one>>24) ^
			LUT(3, two      & 0xFF) ^
			LUT(2, (two>> 8) & 0xFF) ^
			LUT(1, (two>>16) & 0xFF) ^
			LUT(0, two>>24);
		length_bytes -= 8;
	}

	while(length_bytes) // remaining 1 to 7 bytes
	{
		one = data[i++];
		/* [FIX-OCL-03] was (unsigned char*): converts a private pointer to the generic address space, rejected by
		 * NVIDIA's OpenCL compiler ("changes address space of pointer") */
		currentChar = (__private uchar*) &one;
		j=0;
		while (length_bytes && j < 4) 
		{
			length_bytes = length_bytes - 1;
			crc = (crc >> 8) ^ LUT(0, (crc & 0xFF) ^ currentChar[j]);
			j = j + 1;
		}
	}

	res[gid] = ~crc;
}
