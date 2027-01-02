// Build with MSVC /clr and the GUI project's includes, defines and assembly
// references, linking SpinXML.cpp, IOSpinSystem.cpp, Model.cpp,
// isotopes.cpp and orientation.cpp.
#include "SpinXML.h"

int main()
{
    // A positive 45 degree rotation about z gives xy=(2-4)/2 ppm
    String^ input=Path::GetTempFileName();
    String^ output=Path::GetTempFileName();
    try
    {
        File::WriteAllText(input,
            "<spin_system>"
            "<spin id='1' isotope='1H'><coordinates x='0' y='0' z='0'/></spin>"
            "<interaction id='1' kind='shift' units='ppm' spin_a='1'>"
            "<eigenvalues xx='2' yy='4' zz='7'/>"
            "<orientation>"
            "<dcm xx='0.7071067811865476' xy='-0.7071067811865476' xz='0' "
            "yx='0.7071067811865476' yy='0.7071067811865476' yz='0' "
            "zx='0' zy='0' zz='1'/>"
            "</orientation></interaction></spin_system>");

        // Check the principal-axis input and the full tensor written by the GUI
        Isotopes::getAllIsotopes();
        double expected[9]={3,-1,0,-1,3,0,0,0,7};
        bool passed=true;
        for(int pass=0;pass<2;pass++)
        {
            Model^ model=gcnew Model();
            SpinXML^ reader=gcnew SpinXML(pass==0?input:output,IOSpinSystem::FilterType::IMPORT,model);
            if(!reader->LoadFile() || model->InteractionCollection->Count!=1) return 1;
            Tensor^ tensor=safe_cast<Tensor^>(model->InteractionCollection[1]);
            for(int n=0;n<9;n++)
            {
                if(!(Math::Abs(tensor->matrix3x3[n]-expected[n])<1e-12))
                {
                    Console::WriteLine("Pass {0}, entry {1}: {2}",pass,n,tensor->matrix3x3[n]);
                    passed=false;
                }
            }
            if(pass==0)
            {
                SpinXML^ writer=gcnew SpinXML(output,IOSpinSystem::FilterType::EXPORT,model);
                writer->WriteFile(model);
            }
        }
        return passed?0:1;
    }
    finally
    {
        File::Delete(input);
        File::Delete(output);
    }
}
