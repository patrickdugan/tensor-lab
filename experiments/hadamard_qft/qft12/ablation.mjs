// Post-hoc fragmented-state ablation on separate deterministic seeds.
import {ctx} from '../qft07/weyl_cells.mjs';
import {runPlanner} from '../qft11/planner.mjs';
import {directRun} from './direct.mjs';
function ablate(timed=false){const cases=[{p:2,n:31,seed:123011,family:"localized",fragment:5,T:32},{p:2,n:31,seed:123017,family:"localized",fragment:5,T:128},{p:2,n:31,seed:123023,family:"mixed",fragment:5,T:128},{p:2,n:127,seed:123031,family:"localized",fragment:5,T:128},{p:2,n:127,seed:123037,family:"alternating_depth",fragment:5,T:128},{p:3,n:31,seed:123041,family:"broad",fragment:3,T:128},{p:3,n:127,seed:123047,family:"mixed",fragment:3,T:128},{p:2,n:255,seed:123053,family:"alternating_depth",fragment:5,T:256}];const rows=[],timings=[];for(const x of cases){const c={...x,K:64,hard:256,H:4,limit:10000,budget:.07,tailBudget:.03};for(const mode of ["incumbent","early","direct","fourier_only"]){const start=Date.now(),r=mode==="direct"||mode==="fourier_only"?directRun(ctx(c.p,c.n),c,mode==="direct"):runPlanner(ctx(c.p,c.n),c,mode);const {history,...row}=r;rows.push(row);if(timed)timings.push({p:c.p,n:c.n,seed:c.seed,T:c.T,family:c.family,mode,completed:r.completed,wall_ms:Date.now()-start});}}return {receipt:{scope:"POSTHOC_FRAGMENTATION_EVENT_ABLATION",rows},timings};}

export {ablate};
