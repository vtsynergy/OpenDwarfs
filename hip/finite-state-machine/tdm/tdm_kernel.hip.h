#include "hip/hip_runtime.h"
/* CUDA translation of tdm_ocl_kernel.cl (mechanical): one record per thread, DWARF_LS threads/block, guard tid < recordCount. */
// countCandidates
//
// targetEvent - Event that we're looking for, this should be pushed into an array if there are more than 1 episode candidate
// startRecords - start/end times of episode candidate evidence from the previous level
// foundRecords - output, store start/end times for evidence for this level
//
__global__ void writeCandidates( unsigned char targetEvent, float minInterval, float maxInterval, 
		uint2* startRecords, unsigned int* startOffset, uint2* foundRecords, 
		uint recordCount, unsigned char* d_events, float* d_times ) {

	uint tid = blockDim.x*blockIdx.x+threadIdx.x;
	uint2 ep;	// .x is start, .y is end
	uint myIdx, offset;
	float startTime, curTime;

	unsigned int listSize = 0;

	if ( tid < recordCount ) {
		// Retrieve endIndex from startRecords and set to startIdx
		ep = startRecords[tid];
		offset = startOffset[tid];
		myIdx = ep.x;

		// Retrieve interval for this event
		curTime = startTime = d_times[myIdx];

		// Advance through events until minimum interval has been reached
		while( startTime - curTime < minInterval && myIdx > 0 )	{
			myIdx--;
			curTime = d_times[myIdx];
		}

		// While the current event has not exceeded the maximum interval
		while( startTime - curTime <= maxInterval && myIdx > 0) {
			if ( d_events[myIdx] == targetEvent ) {
				foundRecords[offset + listSize].x=myIdx;
				foundRecords[offset + listSize].y=ep.y;
				listSize++;
			}
			myIdx--;
			curTime = d_times[myIdx];
		}
	}
}



// countCandidates
//
// targetEvent - Event that we're looking for, this should be pushed into an array if there are more than 1 episode candidate
// startRecords - start/end times of episode candidate evidence from the previous level
// foundRecords - output, store start/end times for evidence for this level
//
__global__ void countCandidates( unsigned char targetEvent, float minInterval, float maxInterval, 
		uint2* startRecords, uint* foundRecordsCount, uint recordCount, unsigned char* d_events, float* d_times ) {

	uint tid = blockDim.x*blockIdx.x+threadIdx.x;
	uint2 ep;	// .x is start, .y is end
	uint myIdx;
	float startTime, curTime;

	unsigned int listSize = 0;

	if ( tid < recordCount ) {
		// Retrieve endIndex from startRecords and set to startIdx
		ep = startRecords[tid];
		myIdx = ep.x;

		// Retrieve interval for this event
		curTime = startTime = d_times[myIdx];

		// Advance through events until minimum interval has been reached
		while( startTime - curTime < minInterval && myIdx > 0 )	{
			myIdx--;
			curTime = d_times[myIdx];
		}

		// While the current event has not exceeded the maximum interval
		while( startTime - curTime <= maxInterval && myIdx > 0) {
			if ( d_events[myIdx] == targetEvent ) {
				listSize++;
			}//if
			myIdx--;
			curTime = d_times[myIdx];
		}//while
		foundRecordsCount[tid] = listSize;
	}//if
}
