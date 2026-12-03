#!/bin/sh
# Runs the demonstration (ORBITALS /D) in DOSBox without a window and checks the message
# printed on exit ("Bye!").
#   dos/dosbox_test.sh [CORE] [NAME]       defaults: dynamic dosbox
# Writes, in dos/out: NAME-result.txt (what ORBITALS.COM printed), NAME.log (DOSBox
# output), NAME-1.png .. NAME-4.png (screenshots every 10 s). Needs dosbox, Xvfb and
# ImageMagick (import).
set -e
CORE=${1:-dynamic}
NAME=${2:-dosbox}
LIMIT=300
cd "$(dirname "$0")/out"
cat > $NAME.conf <<CONF
[sdl]
output=surface
[dosbox]
machine=svga_s3
memsize=32
[cpu]
core=$CORE
cputype=pentium_slow
cycles=max
[dos]
xms=true
ems=false
[autoexec]
mount c .
c:
ORBITALS.COM /D > RESULT.TXT
exit
CONF
rm -f RESULT.TXT $NAME.log $NAME-result.txt $NAME-?.png
touch RESULT.TXT
Xvfb :77 -screen 0 1024x768x24 >/dev/null 2>&1 &
XPID=$!
sleep 1
DISPLAY=:77 SDL_AUDIODRIVER=dummy timeout $LIMIT dosbox -conf $NAME.conf > $NAME.log 2>&1 &
DPID=$!
for k in 1 2 3 4; do
    sleep 10
    kill -0 $DPID 2>/dev/null || break
    DISPLAY=:77 import -window root $NAME-$k.png || echo "no screenshot $k" >> $NAME.log
done
wait $DPID || echo "DOSBox: exit $?" >> $NAME.log
kill $XPID 2>/dev/null || true
sleep 1
mv RESULT.TXT $NAME-result.txt
cat $NAME.log
echo "--- ORBITALS.COM said:"
cat $NAME-result.txt
grep -q "Bye!" $NAME-result.txt
