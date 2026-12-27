// Build in place of SpinachGui.cpp in the x64 GUI project and run
// the resulting executable. A non-zero exit code indicates failure.
#include "stdafx.h"
#include "IO Formats/Simpson.h"

[STAThreadAttribute]
int main(cli::array<String^>^)
{
    // Keep the atoms beyond the default dipolar threshold
    Isotopes::getAllIsotopes();
    Model^ model=gcnew Model();
    Atom^ carbon=gcnew Atom();
    Atom^ nitrogen=gcnew Atom();
    carbon->isotope=Isotopes::FindIsotope("C",0,13);
    nitrogen->isotope=Isotopes::FindIsotope("N",0,15);
    nitrogen->X=20;
    model->AtomCollection->Add(carbon);
    model->AtomCollection->Add(nitrogen);

    // Supply identical principal values for J in Hz and shift in ppm
    ::Matrix3x3^ matrix=gcnew ::Matrix3x3();
    matrix[0]=94;
    matrix[4]=98;
    matrix[8]=108;
    model->InteractionCollection->Add(gcnew Tensor(carbon,nitrogen,InteractionKind::Jcoupling,matrix));
    model->InteractionCollection->Add(gcnew Tensor(carbon,carbon,InteractionKind::Shift,matrix));

    // Only the J record takes half the traceless zz component
    Simpson writer;
    writer.Initialize_Simpson(model,"pair");
    String^ path=Path::GetTempFileName();
    writer.WriteFile(path);
    String^ output=File::ReadAllText(path);
    File::Delete(path);
    return !(output->Contains("jcoupling 1 2 100.0000 4.0000 0.5000 ")&&
             output->Contains("shift 1 100.0000p 8.0000p 0.5000 "));
}
