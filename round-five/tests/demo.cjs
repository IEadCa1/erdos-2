// Small DOM harness for the offline residue test. Node, no dependencies.
const fs = require("node:fs");
const vm = require("node:vm");
const path = require("node:path");
const assert = require("node:assert/strict");
const html = fs.readFileSync(path.join(__dirname, "../examples/grid.html"), "utf8");
const script = html.split("<script>")[1].split("</script>")[0];
function element(t) {
    return {tag:t, children:[], attrs:{}, events:{}, appendChild(x){this.children.push(x)},
        setAttribute(k,x){this.attrs[k]=x},addEventListener(k,f){this.events[k]=f},
        click(){this.events.click()}};
}
const nodes = new Map([...html.matchAll(/\sid="([^"]+)"/g)].map(m=>[m[1],element("span")]));
const presets = [...html.matchAll(/\sdata-mode="([^"]+)"/g)].map(m=>{
    const b=element("button"); b.dataset={mode:m[1]};return b;
});
const document = {
    createElement:element,
    getElementById(id){assert(nodes.has(id));return nodes.get(id)},
    querySelectorAll(selector){assert.equal(selector,"[data-mode]");return presets}
};
vm.runInNewContext(script,{document});
const cells=nodes.get("board").children.filter(b=>b.tag==="button");
assert.equal(cells.length,84);
function result(id){return Number(nodes.get(id).textContent)}
function close(a,b){assert(Math.abs(a-b)<5.01e-8);}
function labels(){
    const checked=new Set();
    cells.forEach((e,k)=>{
        const v=Number(e.attrs["aria-label"].match(/模 84 余 (\d+)/u)[1]);
        checked.add(v);
        assert.equal(v%12,Math.floor(k/7));
        assert.equal(v%7,k%7);
    });
    assert.equal(checked.size,84);
}
labels();
close(result("common"),211/210);
close(result("adapt"),149/150);
close(result("cellCost"),3);
presets[1].click();
close(result("coarse"),12581/12600);
presets[2].click();
close(result("cellCost"),.6);
assert.equal(nodes.get("sflag").textContent,"未排除");
presets[3].click();
assert(result("common")<1);
for (const b of cells)if(b.attrs["aria-pressed"]==="true")b.click();
close(result("adapt"),1);close(result("cellCost"),0);
for(const b of cells)b.click();
close(result("cellCost"),67.2);labels();
presets[0].click();close(result("common"),211/210);
console.log("PASS 84 CRT labels, four presets, cell toggles and comparison values");

const book = fs.readFileSync(path.join(__dirname, "../examples/contacts.html"), "utf8");
const tabs = [...book.matchAll(/\sdata-case="([^"]+)"/g)].map(m=>{
    const b=element("button"); b.dataset={case:m[1]};return b;
});
const contactNodes=new Map([...book.matchAll(/\sid="([^"]+)"/g)].map(m=>[m[1],element("div")]));
const get=x=>contactNodes.get(x);
get("panels").style={};
get("panels").replaceChildren=function(){this.children=[]};
get("choice").value="0";
vm.runInNewContext(book.split("<script>")[1].split("</script>")[0],{document:{
    createElement:element,
    getElementById:get,
    querySelectorAll(selector){assert.equal(selector,"[data-case]");return tabs;}
}});
assert.equal(get("score").textContent,"1 / 16");
tabs[0].click();assert.equal(get("score").textContent,"0");
tabs[1].click();assert.equal(get("score").textContent,"1 / 9");
let last=0;
for(let j=0;j<96;j++){
  get("choice").value=String(j);
  get("choice").events.input();
  const [a,b]=get("score").textContent.split(" / ").map(Number);
  assert(a/b>=last);last=a/b;
  assert.equal(get("panels").children.length,3);
}
tabs[2].click();assert.equal(get("score").textContent,"1 / 16");
console.log("PASS both contacts, 96 third-law selections and jointly optimized triple");

const entry=fs.readFileSync(path.join(__dirname,"../index.html"),"utf8");
const amounts=[...entry.matchAll(/\sdata-n="([^"]+)"/g)].map(m=>{
    const b=element("button");b.dataset={n:m[1]};return b;
});
const priceNodes=new Map([...entry.matchAll(/\sid="([^"]+)"/g)].map(m=>[m[1],element("div")]));
const lu=x=>priceNodes.get(x);
lu("limit").value="47000000000000";
vm.runInNewContext(entry.split("<script>")[1].split("</script>")[0],{document:{
    getElementById:lu,querySelectorAll(x){assert.equal(x,"[data-n]");return amounts}
}});
assert.equal(lu("bound").textContent,"0.9999511912924648");
assert.equal(lu("verdict").className,"pass");
amounts[2].click();assert.equal(lu("verdict").className,"pass");
const below=lu("bound").textContent;
amounts[3].click();assert.equal(lu("verdict").className,"open");
const above=lu("bound").textContent;
assert(below.startsWith("0.")&&above.startsWith("1."));
const precise=fs.readFileSync(path.join(__dirname,"../logs/gap-precise.log"),"utf8").match(/Gap enclosure 0\.\d+ 0\.(\d+)/)[1];
assert(entry.includes("gap="+BigInt(precise)+"n"));
const results=JSON.parse(fs.readFileSync(path.join(__dirname,"../results.json"),"utf8"));
const proof=results.conditional_counts["16"].full_3;
assert(entry.includes(BigInt(proof.minimum_rows)+"n"));
const receipt=fs.readFileSync(path.join(__dirname,"../logs/fine16.log"),"utf8");
const num=receipt.match(/Test 1 3 840 numerator (\d+)/)[1];
assert(entry.includes(num+"n*scale"));
lu("limit").value="1e16";lu("limit").events.input();assert.equal(lu("bound").textContent,"—");
lu("limit").value="47,000,000,000,000";lu("limit").events.input();
assert.equal(lu("bound").textContent,proof.endpoint_upper);
console.log("PASS conditional row limit, precise inputs and adjacent integers",below,above);
