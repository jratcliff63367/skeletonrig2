#include "NvMemTracker.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>

#pragma warning(disable:4100)

int main(int argc, const char **argv)
{
    MEM_TRACKER::MemTracker *memtracker = MEM_TRACKER::createMemTracker(MEM_TRACKER_VERSION, "NvMemTracker64DEBUG.dll");
    assert(memtracker);
    if (memtracker)
    {
        void *mem1 = malloc(64);
        void *mem2 = malloc(128);
        memtracker->trackAlloc(0, mem1, 64, MEM_TRACKER::MT_MALLOC, "testContext", "mem1", __FILE__, __LINE__);
        memtracker->trackAlloc(0, mem2, 128, MEM_TRACKER::MT_MALLOC, "testContext", "mem2", __FILE__, __LINE__);
        uint32_t saveLen;
        const void *report = memtracker->generateReport(MEM_TRACKER::MRF_SIMPLE_HTML, "test.html", saveLen, false);
        assert(report);
        if (report)
        {
            FILE *fph = fopen("test.html", "wb");
            fwrite(report, saveLen, 1, fph);
            fclose(fph);
            memtracker->releaseReportMemory(report);
        }
        free(mem1);
        free(mem2);
        memtracker->release();
    }

    return 0;
}
