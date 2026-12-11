Info<< "Reading field T\n" << endl;

volScalarField G
(
    IOobject
    (
        "G",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

volScalarField C
(
    IOobject
    (
        "C",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);
// volScalarField T is part of old code
volScalarField T
(
    IOobject
    (
        "T",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);
volScalarField De
(
    IOobject
    (
        "De",
         runTime.timeName(), 
         mesh,
         IOobject::NO_READ,
         IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("De", dimViscosity, 0.0),
    "zeroGradient"
);

volScalarField ke
(
    IOobject
    (
        "ke",
        runTime.timeName(), 
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("ke", dimPower/dimLength/dimTemperature, 0.0),
    "zeroGradient"
);

volScalarField lambda
(
    IOobject
    (
        "lambda",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("lambda", dimless/dimTime, 0.0),
    "zeroGradient"
);

volScalarField R
(
    IOobject
    (
        "R",
        runTime.timeName(), 
        mesh,
        IOobject::NO_READ, 
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("R", dimMass/dimVolume/dimTime, 0.0)
);

// Info<< "Reading field U\n" << endl;

// volVectorField U
// (
//     IOobject
//     (
//         "U",
//         runTime.timeName(),
//         mesh,
//         IOobject::MUST_READ,
//         IOobject::AUTO_WRITE
//     ),
//     mesh
// );


// Info<< "Reading transportProperties\n" << endl;
Info<< "Reading gasLeakProperties\n" << endl;

// IOdictionary transportProperties
// (
//     IOobject
//     (
//         "transportProperties",
//         runTime.constant(),
//         mesh,
//         IOobject::MUST_READ_IF_MODIFIED,
//         IOobject::NO_WRITE
//     )
// );
//Info<< "Reading diffusivity DT\n" << endl;

IOdictionary Properties
(
    IOobject
    (
        "gasLeakProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);

//dimensionedScalar DT("DT", dimViscosity, transportProperties);

//Reading crack Type
const word crackType(Properties.get<word>("crackType"));

if (crackType != "open" && crackType != "mud")
{
    FatalErrorInFunction
        << "crackType must be open or mud, not " << crackType
        << exit(FatalError);
}
Info<< "Crack type: " << crackType << nl << endl;

const scalar xMin(Properties.get<scalar>("xMin"));
const scalar xMax(Properties.get<scalar>("xMax"));
const scalar yIface(Properties.get<scalar>("yIface"));

dimensionedScalar uL("uL", dimVelocity, Properties);
dimensionedScalar uG("uG", dimVelocity, Properties);
dimensionedScalar q("q", dimEnergy/dimMass, Properties);
dimensionedScalar rhoCp("rhoCp", dimEnergy/dimVolume/dimTemperature, Properties);
dimensionedScalar Csat0("Csat0", dimMass/dimVolume, Properties);
dimensionedScalar gammaT("gammaT", dimless/dimTemperature, Properties);
dimensionedScalar Tref("Tref", dimTemperature, Properties);

dimensionedScalar zeroG("zeroG", dimMass/dimVolume, 0.0);
dimensionedScalar zeroF("zeroF", dimless, 0.0);

// material fields
const dictionary& sandDict  = Properties.subDict("sand");
const dictionary& crackDict = Properties.subDict(crackType);
const dictionary& waterDict = Properties.subDict("water");


const vectorField& cellC = mesh.C().primitiveField();

forAll(cellC, celli)
{
    const scalar x = cellC[celli].x();
    const scalar y = cellC[celli].y();

    const bool inBand = (x >= xMin) && (x <= xMax);

    const dictionary* mat = &waterDict;
    if (y < yIface)
    {
        mat = inBand ? &crackDict : &sandDict;
    }

    De[celli]     = mat->get<scalar>("De");
    ke[celli]     = mat->get<scalar>("ke");
    lambda[celli] = mat->get<scalar>("lambda");
}

De.correctBoundaryConditions();
ke.correctBoundaryConditions();
lambda.correctBoundaryConditions();

// ---- Face diffusivities (harmonic mean; mesh is uniform, so the linear
//      interpolation of 1/D gives exactly 2 D1 D2 / (D1 + D2)) ------------
surfaceScalarField DEf("DEf", 1.0/fvc::interpolate(1.0/De));
surfaceScalarField kapf("kapf", 1.0/fvc::interpolate(1.0/ke)/rhoCp);

//phi = u . Sf 
const dimensionedVector uLvec("uLvec", dimVelocity, vector(0, uL.value(), 0)); //only in y provides u
const dimensionedVector uGvec("uGvec", dimVelocity, vector(0, uG.value(), 0));

surfaceScalarField phiL("phiL", uLvec & mesh.Sf());// mesh.Sf() provides Sf
surfaceScalarField phiG("phiG", uGvec & mesh.Sf());

// gas exists only in the crack band, zero the gas flux outside xMin and xMax
const scalar tol = 1e-9;
const surfaceVectorField& Cf = mesh.Cf();

forAll(phiG, facei)
{
    const scalar xf = Cf[facei].x();
    if (xf < xMin - tol || xf > xMax + tol)
    {
        phiG[facei] = 0;
    }
}

forAll(phiG.boundaryField(), patchi)
{
    fvsPatchScalarField& pphi = phiG.boundaryFieldRef()[patchi];
    const fvsPatchVectorField& pCf = Cf.boundaryField()[patchi];

    forAll(pphi, facei)
    {
        const scalar xf = pCf[facei].x();
        if (xf < xMin - tol || xf > xMax + tol)
        {
            pphi[facei] = 0;
        }
    }
}


// ---- Budget accumulators (used by budgets.H) ------------------------------
const label crackPatch = mesh.boundaryMesh().findPatchID("bottomCrack");

if (crackPatch < 0)
{
    FatalErrorInFunction
        << "patch bottomCrack not found" << exit(FatalError);
}

const scalar M0 = fvc::domainIntegrate(G + C).value();
const scalar E0 = fvc::domainIntegrate(rhoCp*(T - Tref)).value();

scalar cumGasFed  = 0;
scalar cumMassOut = 0;
scalar cumHeatOut = 0;
scalar cumTransfer = 0;
scalar cumHeatGen = 0;
scalar massImb = 0;
scalar heatImb = 0;

OFstream budgetFile(runTime.path()/"budget.csv");
budgetFile.precision(12);
budgetFile
    << "time,M_GC,E_T,gasFed,massOut,transferred,heatOut,heatGen,massImb,heatImb"
    << nl;

    // ---- Faces on the plane y = yIface (used by planeFlux.H) ------------------
labelList planeFaces;
scalarList planeSign;
{
    DynamicList<label>  ids;
    DynamicList<scalar> sgn;

    const vectorField& Sfi    = mesh.Sf().primitiveField();
    const vectorField& Cfi    = mesh.Cf().primitiveField();
    const scalarField& magSfi = mesh.magSf().primitiveField();

    forAll(Sfi, facei)
    {
        if
        (
            mag(Cfi[facei].y() - yIface) < 1e-6
         && mag(Sfi[facei].y()) > 0.99*magSfi[facei]
        )
        {
            ids.append(facei);
            sgn.append(Sfi[facei].y() > 0 ? 1.0 : -1.0);
        }
    }
    planeFaces = ids;
    planeSign  = sgn;
}
Info<< "Faces on the y = " << yIface << " plane: " << planeFaces.size() << endl;

scalar cumGasUp = 0;
scalar cumCAdvUp = 0;
scalar cumCDiffUp = 0;

OFstream planeFile(runTime.path()/"planeFlux.csv");
planeFile.precision(12);
planeFile
    << "time,gasUp,cAdvUp,cDiffUp,cumGasUp,cumCAdvUp,cumCDiffUp,cumCUp" << nl;
//#include "createPhi.H"

//#include "createFvOptions.H"
