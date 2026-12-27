// Run from etc/gui in an x64 Visual Studio developer prompt:
// cl /clr /MD /bigobj /EHa /DEIGEN_DONT_VECTORIZE /DNOMINMAX /I. /IEigen
//    /FUSystem.dll /FUSystem.Windows.Forms.dll /FUSystem.Drawing.dll /FUSystem.Data.dll
//    /FUSystem.Xml.dll ../../tests/interfaces/test_orca_gui.cpp "IO Formats/Orca.cpp"
//    "IO Formats/IOSpinSystem.cpp" "System Core/*.cpp"
// test_orca_gui.exe
#include "IO Formats/Orca.h"

// Check the imported bond length, tensor count, and UI warning flag
void Check(String^ output, double length, int count, bool omitted)
{
    String^ path=Path::GetTempFileName();
    try
    {
        File::WriteAllText(path,output);
        Model^ model=gcnew Model();
        Orca^ reader=gcnew Orca(path,model);
        if(!reader->LoadFile() || model->AtomCollection[2]->Z!=length ||
           model->InteractionCollection->GetInterKindCount(InteractionKind::CShielding)!=count ||
           reader->ShieldingOmitted!=omitted)
            throw gcnew Exception("Unexpected ORCA shielding import for:\n"+output);
    }
    finally { File::Delete(path); }
}

int main()
{
    // Shielding calculated at the first hydrogen geometry
    String^ banner="Program Version 5.0.4\n";
    String^ frame="CARTESIAN COORDINATES (ANGSTROEM)\n-----\nH 0 0 0\nH 0 0 0.74\n\n";
    String^ tensor="CHEMICAL SHIELDINGS\nNucleus 0H\nTotal shielding tensor (ppm)\n"
                   "31 0 0\n0 32 0\n0 0 33\n\n";
    String^ output=banner+frame+tensor;
    String^ changed=frame->Replace("0.74","0.82");

    // Distinguish stale shielding from a new calculation or a new job
    Check(output+changed,0.82,0,true);
    Check(output+changed+tensor,0.82,1,false);
    Check(output+banner+changed,0.82,0,false);

    // Repeated coordinates and paired mass tables preserve the original frame
    Check(output+frame,0.74,1,false);
    Check(output+"CARTESIAN COORDINATES (A.U.)\n-----\n0 H 1 0 1.008 0 0 0\n"
                 "1 H 1 0 1.008 0 0 1.398397\n",0.74,1,false);
    return 0;
}
