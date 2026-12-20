# Average Nusselt numbers from the run's time series.
#   nu_vol.out   : time, Nu_vol (<wT>), <T>
#   nu_diss.out  : time, Nu_eps_u (kinetic dissipation), Nu_eps_T (thermal)
#   nu_plate.out : time, Nu_bottom, Nu_top
# "Half" averages use the second half of the record (skips the transient).
nl=`wc -l < nu_vol.out`
nh=`echo "$nl/2" | bc`
nu=`awk -v nh=$nh 'NR>nh {x+=$2; n++} END{print x/n}' nu_vol.out`
echo "Half wT: $nu"
nu=`awk '{x+=$2}END{print x/NR}' nu_vol.out`
echo "Full wT: $nu"
nu=`awk '{x+=$3}END{print x/NR}' nu_vol.out`
echo "Full <T>: $nu"
nu=`awk '{x+=$2}END{print x/NR}' nu_diss.out`
echo "Full kindiss: $nu"
nu=`awk '{x+=$3}END{print x/NR}' nu_diss.out`
echo "Full thediss: $nu"
nu=`awk '{x+=$2; y+=$3}END{print x/NR, y/NR}' nu_plate.out`
echo "Full plate (bottom top): $nu"
