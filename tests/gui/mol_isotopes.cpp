// Compile with /clr, the GUI project settings, System Core, IOSpinSystem.cpp, and MOL.cpp
#include "../../etc/gui/IO Formats/MOL.h"

int main()
{
    // Exercise both isotope encodings and their precedence with abutting coordinates
    String^ path=Path::GetTempFileName();
    try
    {
        for(int k=0;k<4;k++)
        {
            String^ shift=(k==1 ? " 1" : k==3 ? " 2" : " 0");
            String^ record=(k>=2 ? "M  ISO  1   1   2\n" : "");
            File::WriteAllText(path,"Hydrogen\nSpinach\n\n  1  0  0  0  0  0            999 V2000\n"
                                    "-1234.1234-1234.4321    1.5000 H  "+shift+"  0  0  0  0  0  0  0  0  0  0  0\n"+
                                    record+"M  END\n");
            Model^ model=gcnew Model();
            MOL^ reader=gcnew MOL(path,model);
            if(!reader->LoadFile()) return 1;
            Atom^ atom=model->AtomCollection[1];
            if(atom->isotope->Mass!=(k==0 ? 1 : 2) || atom->X!=-1234.1234 ||
               atom->Y!=-1234.4321 || atom->Z!=1.5) return 2;
        }
    }
    finally
    {
        File::Delete(path);
    }
    return 0;
}
