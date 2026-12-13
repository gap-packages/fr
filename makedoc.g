if fail = LoadPackage("AutoDoc", ">= 2022.07.10") then
    Error("AutoDoc 2022.07.10 or newer is required");
fi;
AutoDoc(rec(
    scaffold := rec(
        TitlePage := false,
        includes := [ "chapters.xml" ],
        bib := "frbib.xml",
        entities := rec(
            see := "<Alt Only=\"LaTeX\">$\\to$</Alt><Alt Not=\"LaTeX\">--&tgt;</Alt>",
        ),
    ),
    gapdoc := rec(
        files := [ "PackageInfo.g" ],
        LaTeXOptions := rec( LateExtraPreamble := "\\usepackage{graphicx}" ),
    ),
));

QUIT;
