awk -F': ' '
/Number of particles:/ { n = $2 }
/Pressure drop:/ { p = $2 }
/Average velocity over all realizations:/ { print n, p, $2 }
' OFS="\t" study_results_parametric.txt > output.txt
