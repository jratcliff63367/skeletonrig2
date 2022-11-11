#include <stdint.h>

#ifdef _MSC_VER

#include <windows.h>
#include "SkeletonRig.h"
#include "SkeletonRigFactory.h"

#pragma warning(disable:4100 4127)


extern "C"
{

__declspec(dllexport) skeletonrig::SkeletonRigFactory *createSkeletonRig(uint32_t version,const char *dllName)
{
    if ( version != SKELETON_RIG_VERSION )
    {
        return nullptr;
    }
    if ( skeletonrig::gSkeletonRigFactory == nullptr )
    {
        skeletonrig::gSkeletonRigFactory = skeletonrig::createSkeletonRigFactory();
    }

    return  skeletonrig::gSkeletonRigFactory;
};


};

BOOL APIENTRY DllMain( HANDLE ,
                      DWORD ul_reason_for_call,
                      LPVOID )
{
    switch (ul_reason_for_call)
    {
    case DLL_PROCESS_ATTACH:
        break;
    case DLL_THREAD_ATTACH:
        break;
    case DLL_THREAD_DETACH:
        break;
    case DLL_PROCESS_DETACH:
        break;
    }
    return TRUE;
}
#endif