const fs=require('node:fs'),assert=require('node:assert/strict');
const source=fs.readFileSync(__dirname+'/../docs/atlas.html','utf8');
const nodes=Object.fromEntries([...source.matchAll(/ id="(\w+)"/g)].map(m=>[m[1],{}]));
const document={getElementById:id=>nodes[id]};
const tests=`
assert.equal(choice(5,2)[0],"AB");
assert.equal(choice(4,1)[0],"");
assert.equal(choice(4.5,1.8)[0],"AB");
assert.equal(choice(4.5-1e-8,1.8)[0],"B");
assert.equal(choice(4.5,1.8-1e-8)[0],"A");
assert.equal(choice(23,2)[0],"AC");
assert.equal(choice(23,2,true)[0],"AB");
assert.equal(choice(25,2,true)[0],"AC");
assert(Math.abs(pivot-24.17575148)<1e-7);
assert.equal(choice(pivot-1e-5,2,true)[0],"AB");
assert.equal(choice(pivot+1e-5,2,true)[0],"AC");
for(let m=0;m<=1;m++){
 switchMode(m);
 assert.equal($('map').innerHTML.split('<rect').length,26);
 if(m)assert.equal(choice(2,2)[0],"CD");
 for(const x of [lo,...rows.map(r=>r[5+m]),hi])for(const y of [0,.3,.5,1.1,1.8,2.5]){
   setVal(x,y);
   let [ids,n]=choice(x,y)
   assert(color[ids]&&ids.length==Math.min(2,n));
   for(let k of ['map','forest','tbl','cross','selected','old'])assert(!/NaN|undefined|Infinity/.test($(k).innerHTML || $(k).textContent))
 }
}
assert.equal(stats.length,8);
console.log('PASS: 72 boundary nodes, equality, crossings, 2 policies, 8 contrasts')
`;
eval(source.split('<script>')[1].split('</script>')[0]+tests);
