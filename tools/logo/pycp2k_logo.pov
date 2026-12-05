// pycp2k wordmark. Render on a square canvas, then trim transparent margins.
// The CP2K mask, three layers, sphere radius, material and lights come from
// Ole Schütt's tools/logo/gen_cp2k_logo.py in the CP2K project.
// The separate material follows Nico Holmberg's CP2K CDFT tutorial logo.
#version 3.7;
#include "colors.inc"
#include "textures.inc"

global_settings { assumed_gamma 1.0 }
background { color rgbt <0, 0, 0, 1> }
light_source { <-100, -70, -300> White }
light_source { <40, -20, 50> White }

// Keep the original CP2K coordinates; reframe to include the new prefix.
camera {
  location <-4.98, -9.1, -45.6>
  sky <0.15, 1, 0>
  angle 40
  look_at <-5.5, 0, 0>
}

#declare CpRows = array[8] {
  "XXXX XXXX      X  X",
  "X    X  X XXXX X X ",
  "X    X  X    X XX  ",
  "X    XXXX    X XX  ",
  "X    X    XXXX X X ",
  "XXXX X    X    X  X",
  "          X        ",
  "          XXXX     "
}

// Lowercase p and y have a common x-height and descend below the CP2K baseline.
#declare PyRows = array[8] {
  "         ",
  "         ",
  "XXX  X  X",
  "X  X X  X",
  "X  X X  X",
  "XXX   XXX",
  "X       X",
  "X     XX "
}

#declare Orange = texture {
  finish { Shiny ambient 0.3 }
  pigment { color rgb <1, 0.2, 0> }
}
#declare Blue = texture {
  finish { Shiny ambient 0.20 diffuse 0.58 }
  pigment { color rgb <0.035, 0.30, 0.59> }
}

#macro Lettering(Rows, Offset, Surface)
  #for (Layer, 0, 2)
    #for (Row, 0, 7)
      #local Line = Rows[Row];
      #for (Col, 0, strlen(Line)-1)
        #if (strcmp(substr(Line, Col+1, 1), "X") = 0)
          sphere { <Offset+Col, 3-Row, -Layer>, 0.73 texture { Surface } }
        #end
      #end
    #end
  #end
#end

Lettering(CpRows, -9, Orange)
Lettering(PyRows, -20, Blue)
