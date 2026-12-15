#!/usr/bin/env python3
"""Prepara los casos OpenFOAM de codo-tuberia: vivo, curvado y recto.

Agua a Re = 2 000 en tubo D = 0,04 m: velocidad media U = 0,05 m/s,
nu = 1e-6 m2/s, laminar estacionario con simpleFoam. Crea 0/, constant/
y system/ de cada caso en casos/<nombre>/.
"""
import os

U_MEDIA = 0.05   # velocidad media de entrada [m/s], Re = U*D/nu = 2000
NU = 1e-6        # viscosidad cinemática del agua [m2/s]

CABECERA = """/*--------------------------------*- C++ -*----------------------------------*\\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     |
    \\\\  /    A nd           | www.openfoam.com
     \\\\/     M anipulation  |
\\*---------------------------------------------------------------------------*/
FoamFile
{{
    version     2.0;
    format      ascii;
    class       {clase};
    object      {objeto};
}}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
"""


def escribir(ruta, clase, objeto, cuerpo):
    """Escribe un diccionario OpenFOAM con cabecera estándar.

    Parámetros: ruta destino, clase y objeto FoamFile, cuerpo del archivo.
    Devuelve nada.
    """
    os.makedirs(os.path.dirname(ruta), exist_ok=True)
    with open(ruta, "w") as f:
        f.write(CABECERA.format(clase=clase, objeto=objeto))
        f.write(cuerpo)


def preparar(nombre):
    """Crea el caso OpenFOAM completo para un geometría dada.

    Parámetro: nombre del caso (vivo, curvado, recto). Devuelve la ruta.
    """
    base = f"casos/{nombre}"
    escribir(f"{base}/0/U", "volVectorField", "U", f"""
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform ({U_MEDIA} 0 0);
boundaryField
{{
    inlet
    {{
        // Perfil parabólico desarrollado: U = 2*Umedia*(1-(r/R)^2).
        type            codedFixedValue;
        value           uniform ({U_MEDIA} 0 0);
        name            perfilParabolico;
        code
        #{{
            const fvPatch& patch = this->patch();
            const vectorField& Cf = patch.Cf();
            vectorField& field = *this;
            forAll(Cf, i)
            {{
                const scalar r2 = sqr(Cf[i].y()) + sqr(Cf[i].z());
                const scalar u = 2*{U_MEDIA}*(1 - r2/sqr(0.02));
                field[i] = vector(max(u, 0.0), 0, 0);
            }}
        #}};
    }}
    outlet  {{ type zeroGradient; }}
    walls   {{ type noSlip; }}
}}
""")
    escribir(f"{base}/0/p", "volScalarField", "p", """
dimensions      [0 2 -2 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    inlet   { type zeroGradient; }
    outlet  { type fixedValue; value uniform 0; }
    walls   { type zeroGradient; }
}
""")
    escribir(f"{base}/constant/transportProperties", "dictionary",
             "transportProperties", f"""
transportModel  Newtonian;
nu              {NU};
""")
    escribir(f"{base}/constant/momentumTransport", "dictionary",
             "momentumTransport", """
simulationType  laminar;
""")
    escribir(f"{base}/system/controlDict", "dictionary", "controlDict", """
application     foamRun;
solver          incompressibleFluid;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         3000;
deltaT          1;
writeControl    timeStep;
writeInterval   1000;
purgeWrite      0;
writeFormat     ascii;
writePrecision  8;
runTimeModifiable true;
functions
{
    flujoEntrada
    {
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        writeControl    writeTime;
        select          patch;
        patch           inlet;
        operation       sum;
        writeFields     false;
        fields          (phi);
    }
    flujoSalida
    {
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        writeControl    writeTime;
        select          patch;
        patch           outlet;
        operation       sum;
        writeFields     false;
        fields          (phi);
    }
    presionEntrada
    {
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        writeControl    writeTime;
        select          patch;
        patch           inlet;
        operation       areaAverage;
        writeFields     false;
        fields          (p);
    }
    presionSalida
    {
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        writeControl    writeTime;
        select          patch;
        patch           outlet;
        operation       areaAverage;
        writeFields     false;
        fields          (p);
    }
}
""")
    escribir(f"{base}/system/fvSchemes", "dictionary", "fvSchemes", """
ddtSchemes      { default steadyState; }
gradSchemes     { default Gauss linear; }
divSchemes
{
    default         none;
    div(phi,U)      Gauss upwind;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes   { default corrected; }
""")
    escribir(f"{base}/system/fvSolution", "dictionary", "fvSolution", """
solvers
{
    p
    {
        solver          GAMG;
        tolerance       1e-8;
        relTol          0.01;
        smoother        GaussSeidel;
    }
    U
    {
        solver          smoothSolver;
        smoother        GaussSeidel;
        tolerance       1e-9;
        relTol          0.1;
    }
}
SIMPLE
{
    nNonOrthogonalCorrectors 1;
    consistent      yes;
    residualControl
    {
        p           1e-7;
        U           1e-8;
    }
}
relaxationFactors
{
    equations
    {
        U           0.7;
    }
}
""")
    escribir(f"{base}/system/decomposeParDict", "dictionary",
             "decomposeParDict", """
numberOfSubdomains 2;
method          scotch;
""")
    return base


def main():
    """Prepara los tres casos e imprime sus rutas."""
    for nombre in ("vivo", "curvado", "recto"):
        print("caso listo:", preparar(nombre))


if __name__ == "__main__":
    main()
