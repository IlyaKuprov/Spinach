#include "../StdAfx.h"
#include "MOL.h"


//Definitions
#define AtomCollection  SystemModel->AtomCollection


/**
*\file MOL.cpp
*/

/**
* @brief Constructor of MOL format
* @param filename Name of the file to be read.
* @param model The model where the imported data will be saved.
*/
MOL::MOL(System::String^ filename, Model^% model)
{
	SystemModel=model;
	FileName=filename;
	ReadingFile = gcnew StreamReader(filename);
	FormatName="MOL";
}

/**
* @brief Main function for opening and reading file
* @return Returns false if the format does not seem to be correct.
*/
bool MOL::LoadFile(void)
{
	bool  OK = true;

	//Turn off Refreshing for faster importing
	AtomCollection->Refreshing=false;

	
	//Read the file until the end of it and as long flag OK is true
	while (!ReadingFile->EndOfStream  && OK )
	{
		int totalAtoms=0;					//total number of atoms in the system
		int totalBonds=0;					//total number of bonds in the system
		String^ fileline=gcnew String("");  //line

		try {
			//Read comments 3 lines
			fileline=ReadLine();
			fileline=ReadLine();
			fileline=ReadLine();

			//Read number of atoms and Bonds
			fileline=ReadLine();
            if(fileline==nullptr || fileline->Length<6 || fileline->Contains("V3000") ||
                !Int32::TryParse(fileline->Substring(0,3),totalAtoms) ||
                !Int32::TryParse(fileline->Substring(3,3),totalBonds) || totalAtoms<0 || totalBonds<0)
                OK=false;
		}
		catch(Exception ^ e)
		{
			throw gcnew Exception("Unexpected end of file in Line "+LineCount+":"+e->Message) ;
		};

		
        if(!OK) break;
        // Defer isotope assignment until the property block has been read
        auto atoms=gcnew cli::array<Atom^>(totalAtoms);
        auto shifts=gcnew cli::array<int>(totalAtoms);
        auto masses=gcnew cli::array<int>(totalAtoms);
		for(int i=0;i<totalAtoms;i++)
		{
			//Try to read a line from the file
			try {fileline=ReadLine();}
			catch(Exception ^ e)
			{
				throw gcnew Exception("Unexpected end of file in Line "+LineCount+":"+e->Message);
			};

            if(fileline==nullptr || fileline->Length<34)
                throw gcnew Exception("Problem in Reading Atom and Coordinates in Line "+LineCount+".");
            Atom^ atom=gcnew Atom();
            atom->X=Double::Parse(fileline->Substring(0,10),System::Globalization::CultureInfo::InvariantCulture);
            atom->Y=Double::Parse(fileline->Substring(10,10),System::Globalization::CultureInfo::InvariantCulture);
            atom->Z=Double::Parse(fileline->Substring(20,10),System::Globalization::CultureInfo::InvariantCulture);
            atom->isotope=Isotopes::FindIsotope(fileline->Substring(31,3)->Trim(),0,0);
            atoms[i]=atom;
            if(fileline->Length>=36 && fileline->Substring(34,2)->Trim()!="")
                shifts[i]=Int32::Parse(fileline->Substring(34,2));
		};

	   //Read the bond format: 2  1  1  0  0  0  0          //
		for(int i=0;i<totalBonds;i++)
		{
			fileline=ReadLine();
            int first,second;
            if(fileline==nullptr || fileline->Length<9 ||
                !Int32::TryParse(fileline->Substring(0,3),first) ||
                !Int32::TryParse(fileline->Substring(3,3),second) ||
                first<1 || first>totalAtoms || second<1 || second>totalAtoms)
                throw gcnew Exception("Problem in Reading Bonds in Line "+LineCount+".");
		};
        // V2000 M  ISO records supersede the atom-block mass differences
        bool explicit_masses=false;
        while((fileline=ReadLine())!=nullptr && fileline->Trim()!="M  END")
        {
            if(fileline->StartsWith("A  ") || fileline->StartsWith("G  "))
            {
                ReadLine();
                continue;
            }
            if(!fileline->StartsWith("M  ISO")) continue;
            explicit_masses=true;
            int count=Int32::Parse(fileline->Substring(6,3));
            if(count<1 || count>8 || fileline->Length<9+8*count)
                throw gcnew Exception("Invalid isotope record in line "+LineCount+".");
            for(int k=0;k<count;k++)
            {
                int index=Int32::Parse(fileline->Substring(9+8*k,4))-1;
                int mass=Int32::Parse(fileline->Substring(13+8*k,4));
                if(index<0 || index>=totalAtoms || mass<0)
                    throw gcnew Exception("Invalid isotope assignment in line "+LineCount+".");
                masses[index]=mass;
            }
        }
        OK=(fileline!=nullptr);
        if(!OK) break;

        // Most abundant nuclide by atomic number, not the default magnetic isotope
        static const int reference[]={
              0,  1,  4,  7,  9, 11, 12, 14, 16, 19,
             20, 23, 24, 27, 28, 31, 32, 35, 40, 39,
             40, 45, 48, 51, 52, 55, 56, 59, 58, 63,
             64, 69, 74, 75, 80, 79, 84, 85, 88, 89,
             90, 93, 98,  0,102,103,106,107,114,115,
            120,121,130,127,132,133,138,139,140,141,
            142,  0,152,153,158,159,164,165,166,169,
            174,175,180,181,184,187,192,193,195,197,
            202,205,208,209,  0,  0,  0,  0,  0,  0,
            232,231,238};

        // Require exact masses even for elements with only one magnetic isotope
        for(int k=0;k<totalAtoms;k++)
        {
            int number=atoms[k]->isotope->AtomNumber;
            int mass=masses[k];
            if(!explicit_masses && shifts[k]!=0)
            {
                if(number<=0 || number>=sizeof(reference)/sizeof(int) || !reference[number] ||
                   shifts[k]<-3 || shifts[k]>4 || reference[number]+shifts[k]<=0)
                    throw gcnew Exception("Unsupported mass difference at atom "+(k+1)+". Use M  ISO.");
                mass=reference[number]+shifts[k];
            }
            if(mass!=0)
                atoms[k]->isotope=Isotopes::FindIsotope(nullptr,number,mass);
        }
        for each(Atom^ atom in atoms) AtomCollection->Add(atom);
        break;

	}

	//Turn on again Refreshing which causes calculation of bonds
	AtomCollection->Refreshing=true;
	ReadingFile->Close();
	return OK;

}

